#!/usr/bin/env python3
"""Generate isolated AMPT batches, calibrate centrality, or accumulate ROOT correlations."""
import argparse
import copy
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import secrets
import shutil
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
DEFAULT_AMPT = Path('/home/mima/下载/ampt-v1_51-v2_51/Ampt-v1.51-v2.51')
AXIS_KEYS = ['axisDeltaPhi', 'axisDeltaEta', 'axisPtAssoc', 'axisPtTrigger', 'axisMult']
SCHEMA = 'ampt-correlation-v2-5d'


def canonical(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(',', ':'))


def sha(value):
    return hashlib.sha256(value.encode()).hexdigest()


def file_sha(path):
    result = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def atomic_json(path, value):
    temp = path.with_name(path.name + '.tmp')
    with open(temp, 'w') as stream:
        json.dump(value, stream, ensure_ascii=False, indent=2)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(temp, path)


def o2_axis(value):
    v = list(map(float, value['values']))
    if v[0] == 0:  # O2 VARIABLE_WIDTH sentinel
        edges = v[1:]
    else:
        if len(v) != 3 or int(v[0]) != v[0] or v[0] <= 0:
            raise ValueError('Invalid O2 fixed-width axis')
        n = int(v[0]); edges = [v[1] + (v[2] - v[1]) * i / n for i in range(n + 1)]
    validate_edges(edges)
    return edges


def validate_edges(edges):
    if len(edges) < 2 or not all(math.isfinite(x) for x in edges) or any(b <= a for a, b in zip(edges, edges[1:])):
        raise ValueError('Axis edges must be finite and strictly increasing')


def get_option(obj, group, key, default=None):
    return obj.get(group + '.' + key, obj.get(group, {}).get(key, default))


def import_o2(path, output):
    data = json.loads(path.read_text())
    # Supports the usual dpl-config.json and train workflow exports.
    if 'h-strange-correlation' in data:
        task = data['h-strange-correlation']; filt = data.get('h-strange-correlation-filter', {})
    else:
        tasks = {}
        for flow in data.get('workflows', []):
            tasks.update(flow.get('configuration', {}))
        task = tasks.get('h-strange-correlation', {})
        filt = tasks.get('h-strange-correlation-filter', {})
    axes = {}
    for key in AXIS_KEYS:
        value = get_option(task, 'axesConfigurations', key)
        if value is None:
            raise ValueError(f'{path}: missing h-strange-correlation.axesConfigurations.{key}')
        axes[key] = o2_axis(value)
    truthy = lambda x: str(x).lower() in ('1', 'true')
    if truthy(get_option(task, 'masterConfigurations', 'doMirroringInDelataEta', False)):
        raise ValueError('Mirrored delta-eta input is not supported; use signed delta-eta axes')
    if truthy(task.get('useTheLeadingParticleAsTrigger', False)):
        raise ValueError('Leading-trigger selection must be implemented explicitly before use')
    config = {
        'schema': SCHEMA, 'source_o2_json': str(path.resolve()),
        'axes': axes, 'eta_max': 0.8,
        'trigger_pt_min': float(get_option(filt, 'generalSelections', 'triggerPtCutMin', axes['axisPtTrigger'][0])),
        'trigger_pt_max': float(get_option(filt, 'generalSelections', 'triggerPtCutMax', axes['axisPtTrigger'][-1])),
        'mix_depth': int(get_option(task, 'masterConfigurations', 'mixingParameter', 100)),
        'ft0c_eta': [-3.3, -2.1],
        'randomize_reaction_plane': True,
        'trigger_definition': 'all charged hadrons (abs(PDG)>100), excluding leptons',
        'associate_pdg': [310, 3122, -3122],
        'mixed_weight': 'raw unit weight per pair',
    }
    atomic_json(output, config)
    print('Imported five axes and mixing depth:', output)


def load_config(path):
    cfg = json.loads(path.read_text())
    if cfg['schema'] != SCHEMA:
        raise ValueError('Unsupported config schema')
    for key in AXIS_KEYS:
        validate_edges(cfg['axes'][key])
    if cfg['mix_depth'] <= 0 or cfg['eta_max'] <= 0:
        raise ValueError('Invalid mixing depth or eta cut')
    if not cfg['ft0c_eta'][0] < cfg['ft0c_eta'][1]:
        raise ValueError('Invalid FT0C window')
    if cfg['axes']['axisMult'][0] != 0 or cfg['axes']['axisMult'][-1] != 100:
        raise ValueError('Centrality axis must span 0 to 100')
    if cfg['trigger_definition'] != 'all charged hadrons (abs(PDG)>100), excluding leptons' or cfg['associate_pdg'] != [310, 3122, -3122] or cfg['mixed_weight'] != 'raw unit weight per pair':
        raise ValueError('Unsupported particle definition or weighting; change backend explicitly')
    return cfg


def template_parameters(text, cfg):
    lines = text.splitlines(keepends=True)
    if len(lines) < 30:
        raise ValueError('Expected the current 30-line AMPT 2.51 input format')
    if int(lines[23].split()[0]) != 0:
        raise ValueError('Turn off K0Short weak decays (line 24) to analyze generated K0Short')
    # Only workflow controls are changed. Collision energy/system and model parameters are retained.
    def replace(index, value):
        comment = lines[index].split('!', 1)
        lines[index] = str(value) + ('  !' + comment[1].rstrip('\n') if len(comment) == 2 else '') + '\n'
    replace(21, 11)  # HIJING runtime seed
    if cfg['randomize_reaction_plane']:
        replace(29, 1)
    normalized = []
    for i, line in enumerate(lines[:30]):
        normalized.append('<runtime>' if i in (8, 22) else line.split('!', 1)[0].strip())
    return lines, normalized


def build_job(args, cfg, output, action, source, batch, digest, key, fingerprint, expected=-1, final=False):
    entries = {
        'action': action, 'data': str(source or ''), 'output': str(output),
        'calibration': str(args.calibration.resolve()) if getattr(args, 'calibration', None) else '',
        'batch': batch, 'digest': digest, 'fingerprint': fingerprint, 'calibrationKey': key,
        'mode': getattr(args, 'centrality', 'b'),
        'plots': str(output.parent / 'plots') if action == 'analyze' and not args.no_plots else '',
        'etaMax': cfg['eta_max'], 'ftMin': cfg['ft0c_eta'][0], 'ftMax': cfg['ft0c_eta'][1],
        'triggerMin': cfg['trigger_pt_min'], 'triggerMax': cfg['trigger_pt_max'],
        'mixDepth': cfg['mix_depth'], 'expected': expected,
        'finalize': int(final), 'minCalibration': args.min_calibration_events,
    }
    job = output.parent / 'current_job.txt'
    with open(job, 'w') as stream:
        for name, value in entries.items():
            stream.write(name + ' ' + (json.dumps(value, ensure_ascii=False) if isinstance(value, str) else str(value)) + '\n')
        for i, keyname in enumerate(AXIS_KEYS):
            edges = cfg['axes'][keyname]
            stream.write('axis ' + str(i) + ' ' + str(len(edges)) + ' ' + ' '.join(format(x, '.17g') for x in edges) + '\n')
    return job


def run_root(args, job):
    # JSON is used as a C++ string literal here; subprocess does not invoke a shell.
    invocation = str(HERE / 'ampt_batch.C') + '(' + json.dumps(str(job), ensure_ascii=False) + ')'
    subprocess.run([args.root, '-l', '-b', '-q', invocation], check=True)


def prepare_work(ampt, out, template):
    work = out / 'work'; work.mkdir(exist_ok=True)
    (work / 'ana').mkdir(exist_ok=True)
    for source in [ampt / 'ampt', *ampt.glob('*.tbl'), *ampt.glob('eps09s*.dat')]:
        target = work / source.name
        if not target.exists():
            target.symlink_to(source.resolve())
        elif not target.is_symlink() or target.resolve() != source.resolve():
            raise ValueError('Unexpected file in managed work directory: ' + str(target))
    (out / 'input.template.ampt').write_text(''.join(template))
    return work


def generate(args, out, work, template, pending):
    for path in (work / 'ana').iterdir():
        if not path.is_file() or path.is_symlink():
            raise ValueError('Unexpected file in managed ana directory: ' + str(path))
        path.unlink()  # Only the isolated previous batch is removed.
    lines = copy.copy(template)
    lines[8] = f"{pending['count']}  ! NEVNT (managed batch)\n"
    lines[22] = f"{pending['seed']}  ! HIJING seed (also supplied at runtime)\n"
    (work / 'input.ampt').write_text(''.join(lines))
    shutil.copy2(work / 'input.ampt', work / 'ana' / 'input.ampt')
    log = out / 'logs' / f"batch_{pending['index']:06d}.log"
    print(f"Generating batch {pending['index']}: {pending['count']} events, seed={pending['seed']}, log={log}", flush=True)
    with open(log, 'w') as stream:
        subprocess.run([str(work / 'ampt')], cwd=work, input=str(pending['seed']) + '\n', text=True, stdout=stream, stderr=subprocess.STDOUT, check=True)
    data = work / 'ana' / 'ampt.dat'
    if not data.is_file():
        raise ValueError('AMPT did not produce ampt.dat; see ' + str(log))
    return data


def campaign(args):
    cfg = load_config(args.config.resolve())
    ampt = args.ampt_dir.resolve(); out = args.output.resolve(); out.mkdir(parents=True, exist_ok=True)
    # One process owns a campaign's histogram and generation directory.
    with open(out / '.lock', 'a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError('This campaign is already running')
        if not (ampt / 'ampt').is_file():
            subprocess.run(['make'], cwd=ampt, check=True)
        source_text = (ampt / 'input.ampt').read_text()
        template, normalized = template_parameters(source_text, cfg)
        physics = {'schema': SCHEMA, 'input_parameters': normalized, 'binary_sha256': file_sha(ampt / 'ampt'),
                   'ft0c_eta': cfg['ft0c_eta'], 'ft0c_definition': 'all final charged particles, no ancestry information'}
        calibration_key = sha(canonical(physics))
        action = args.command
        output = out / ('centrality.root' if action == 'calibrate' else 'AnalysisResults.root')
        cal_hash = ''
        if action == 'analyze':
            if not args.calibration or not args.calibration.is_file():
                raise ValueError('--calibration must point to the frozen centrality.root')
            if args.calibration.resolve() == output:
                raise ValueError('Calibration and histogram output must differ')
            cal_hash = file_sha(args.calibration)
        identity = {'schema': SCHEMA, 'physics': physics, 'action': action}
        identity['backend_sha256'] = file_sha(HERE / 'ampt_batch.C')
        if action == 'analyze':
            identity.update(config=cfg, centrality=args.centrality, calibration_sha256=cal_hash)
        fingerprint = sha(canonical(identity))
        statepath = out / 'state.json'
        if statepath.exists():
            state = json.loads(statepath.read_text())
            if state['fingerprint'] != fingerprint:
                raise ValueError('Campaign configuration changed; use a new --output directory')
        else:
            if output.exists():
                raise ValueError('Output ROOT exists without state.json; use a new output directory')
            state = {'fingerprint': fingerprint, 'events_done': 0, 'batches': [], 'pending': None,
                     'mode': action, 'created': time.strftime('%Y-%m-%d %H:%M:%S')}
            atomic_json(statepath, state)
            atomic_json(out / 'config.snapshot.json', cfg)
            atomic_json(out / 'physics.json', physics)
            (out / 'input.original.ampt').write_text(source_text)
        if args.input:
            data = args.input.resolve(); digest = file_sha(data)
            batch = 'file_' + digest
            if any(b['id'] == batch for b in state['batches']):
                if action == 'calibrate' and args.finalize:
                    job = build_job(args, cfg, output, 'finalize', None, 'freeze', fingerprint,
                                    calibration_key, fingerprint, final=True)
                    run_root(args, job)
                print('Input already processed; nothing added'); return
            before = state['events_done']
            job = build_job(args, cfg, output, action, data, batch, digest, calibration_key, fingerprint, final=args.finalize)
            run_root(args, job)
            # Input event count is read with the same strict header/row framing.
            count = count_events(data)
            state['events_done'] = before + count
            state['batches'].append({'id': batch, 'sha256': digest, 'count': count})
            atomic_json(statepath, state)
            print('Saved:', output); return
        if args.events <= 0 or args.batch_size <= 0:
            raise ValueError('--events and --batch-size must be positive')
        if action == 'calibrate' and args.events < args.min_calibration_events:
            raise ValueError('Requested sample is below --min-calibration-events')
        (out / 'logs').mkdir(exist_ok=True)
        work = prepare_work(ampt, out, template)
        while state['events_done'] < args.events:
            pending = state['pending']
            if pending is None:
                used = {b.get('seed') for b in state['batches']}
                seed = secrets.randbelow(900000000) + 1
                while seed in used:
                    seed = secrets.randbelow(900000000) + 1
                index = len(state['batches']) + 1
                pending = {'index': index, 'id': f'batch_{index:06d}', 'count': min(args.batch_size, args.events - state['events_done']),
                           'seed': seed, 'phase': 'generating'}
                state['pending'] = pending; atomic_json(statepath, state)
            data = work / 'ana' / 'ampt.dat'
            if pending['phase'] == 'generating':
                data = generate(args, out, work, template, pending)
                pending['sha256'] = file_sha(data)
                pending['phase'] = 'generated'; atomic_json(statepath, state)
            if file_sha(data) != pending['sha256']:
                raise ValueError('Pending raw data changed; refusing to overwrite or process it')
            final = action == 'calibrate' and state['events_done'] + pending['count'] >= args.events
            job = build_job(args, cfg, output, action, data, pending['id'], pending['sha256'], calibration_key, fingerprint,
                            expected=pending['count'], final=final)
            run_root(args, job)
            # Only after the ROOT transaction commits may the next generation replace raw data.
            state['events_done'] += pending['count']
            state['batches'].append(dict(pending)); state['pending'] = None
            atomic_json(statepath, state)
            print(f"Checkpoint committed: {state['events_done']}/{args.events}, {output}", flush=True)
        print('Campaign complete:', output)


def count_events(path):
    count = 0
    with open(path) as stream:
        for line in stream:
            if not line.strip():
                continue
            row = line.split()
            if len(row) != 11:
                raise ValueError('Invalid AMPT header')
            n = int(row[2])
            if n < 0:
                raise ValueError('Negative particle count')
            for _ in range(n):
                row = next(stream, '').split()
                if len(row) != 9:
                    raise ValueError('Incomplete AMPT particle rows')
            count += 1
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest='command', required=True)
    imp = subs.add_parser('import-config', help='Import the five O2 histogram axes')
    imp.add_argument('o2_json', type=Path)
    imp.add_argument('--output', type=Path, default=HERE / 'config.json')
    for name in ('calibrate', 'analyze'):
        p = subs.add_parser(name)
        p.add_argument('--config', type=Path, default=HERE / 'config.json')
        p.add_argument('--ampt-dir', type=Path, default=DEFAULT_AMPT)
        p.add_argument('--output', type=Path, required=True, help='Dedicated campaign directory')
        p.add_argument('--events', type=int, default=10000, help='Total target events, including already committed batches')
        p.add_argument('--batch-size', type=int, default=1000)
        p.add_argument('--input', type=Path, help='Analyze one existing ampt.dat without generating events')
        p.add_argument('--root', default='root')
        p.add_argument('--min-calibration-events', type=int, default=10000)
        p.add_argument('--no-plots', action='store_true')
        p.add_argument('--finalize', action='store_true', help='Freeze calibration after ingesting --input')
        p.add_argument('--centrality', choices=('b', 'ft0c'), default='b')
        p.add_argument('--calibration', type=Path)
    args = parser.parse_args()
    if args.command == 'import-config':
        import_o2(args.o2_json, args.output)
    else:
        campaign(args)


if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        print('\nInterrupted. Run the same command to resume from the checkpoint.', file=sys.stderr)
        sys.exit(130)
    except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as error:
        print('ERROR:', error, file=sys.stderr)
        sys.exit(1)
