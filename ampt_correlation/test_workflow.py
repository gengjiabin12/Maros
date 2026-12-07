#!/usr/bin/env python3
"""Integration checks: known SE/ME counts, five axes, continuation, retries and errors."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def invoke(*args, success=True):
    p = subprocess.run(
        [sys.executable, str(HERE / "run_ampt.py"), *map(str, args)],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    if (p.returncode == 0) != success:
        raise AssertionError(p.stdout)
    return p.stdout


def row(pid, pt, eta=0.0, phi=0.0):
    return f"{pid} {pt*math.cos(phi):.17g} {pt*math.sin(phi):.17g} {pt*math.sinh(eta):.17g} .5 0 0 0 1\n"


def event(number, b, forward, pairs=True):
    rows = [row(211, 1.0, -2.5) for _ in range(forward)]
    if pairs:
        rows += [
            row(211, 10.0),
            row(310, 2.0, 0.0, 0.2),
            row(3122, 2.0, -0.1, 1.0),
            row(-3122, 2.0, 0.1, -2.0),
            row(11, 10.0),
            row(2112, 10.0),
            row(211, 10.0, 0.81),
            row(211, 15.0),
            row(310, 8.0),
            "2212 0 0 2680 .94 0 0 0 .2\n",
        ]
    return f"{number} 1 {len(rows)} {b} 1 1 0 1 0 1 0\n" + "".join(rows)


def main():
    with tempfile.TemporaryDirectory(
        prefix="ampt-integration-", dir=HERE / "validation"
    ) as tmp:
        tmp = Path(tmp)
        cfg = json.loads((HERE / "config.json").read_text())
        cfg["mix_depth"] = 2
        config = tmp / "config.json"
        config.write_text(json.dumps(cfg))
        common = ["--config", config, "--no-plots"]
        samples = tmp / "cal.dat"
        samples.write_text(
            "".join(event(i, float(i), 5 - i, False) for i in range(1, 5))
        )
        caldir = tmp / "calibration"
        cal = caldir / "centrality.root"
        invoke(
            "calibrate",
            "--input",
            samples,
            "--output",
            caldir,
            "--min-calibration-events",
            4,
            *common,
        )
        # Freezing an already-ingested file must not add its events a second time.
        invoke(
            "calibrate",
            "--input",
            samples,
            "--output",
            caldir,
            "--min-calibration-events",
            4,
            "--finalize",
            *common,
        )
        records = [event(i, 2.0, 3) for i in range(1, 7)]
        first = tmp / "first.dat"
        second = tmp / "second.dat"
        whole = tmp / "whole.dat"
        first.write_text("".join(records[:3]))
        second.write_text("".join(records[3:]))
        whole.write_text("".join(records))
        split = tmp / "split"
        direct = tmp / "direct"
        ft0c = tmp / "ft0c"

        def analyze(data, out, mode="b", success=True):
            return invoke(
                "analyze",
                "--input",
                data,
                "--output",
                out,
                "--calibration",
                cal,
                "--centrality",
                mode,
                *common,
                success=success,
            )

        analyze(first, split)
        # Simulate a crash after ROOT commit but before state.json commit.
        statepath = split / "state.json"
        state = json.loads(statepath.read_text())
        state["events_done"] = 0
        state["batches"] = []
        statepath.write_text(json.dumps(state))
        assert "Already committed" in analyze(first, split)
        analyze(second, split)
        assert "already processed" in analyze(second, split)
        analyze(whole, direct)
        analyze(whole, ft0c, "ft0c")
        before = (split / "AnalysisResults.root").read_bytes()
        broken = tmp / "broken.dat"
        broken.write_text("10 1 2 2 1 1 0 1 0 1 0\n" + row(310, 2))
        assert "Truncated event" in analyze(broken, split, success=False)
        assert (
            before == (split / "AnalysisResults.root").read_bytes()
        ), "Failed batch replaced committed histograms"
        changed = json.loads(config.read_text())
        changed["mix_depth"] = 3
        config.write_text(json.dumps(changed))
        assert "configuration changed" in analyze(whole, split, success=False)
        # Check ROOT contents independently of the backend, including every dense bin.
        macro = tmp / "check.C"
        macro.write_text(
            r"""
#include <cmath>
#include <iostream>
#include "TFile.h"
#include "THn.h"
#include "TH2D.h"
#include "TParameter.h"
#include "TSystem.h"
void check() {
  const char* names[]={"K0Short","Lambda","AntiLambda"};
  const char* files[]={"SPLIT","DIRECT","FT0C"};
  auto fail=[](const char* s){std::cerr<<s<<std::endl;gSystem->Exit(1);};
  TFile split(files[0]),direct(files[1]),ft0c(files[2]);TFile* fs[]={&split,&direct,&ft0c};
  for(auto f:fs) {
    if(f->IsZombie() || f->Get<TParameter<Long64_t>>("events")->GetVal()!=6) {fail("event total");return;}
    auto tr=f->Get<TH2D>("h-strange-correlation/QA/hTriggers");
    if(!tr||tr->Integral()!=6) {fail("trigger selection");return;}
  }
  for(int m=0;m<2;++m)for(int s=0;s<3;++s) {
    std::string path=std::string("h-strange-correlation/")+(m?"mixedEvent/Signal/":"sameEvent/Signal/")+names[s];
    THnF* h[3];for(int k=0;k<3;++k)h[k]=fs[k]->Get<THnF>(path.c_str());
    if(!h[0]||!h[1]||!h[2]) {fail("missing histogram");return;}
    for(int k=0;k<3;++k) if(h[k]->GetNdimensions()!=5 || h[k]->GetEntries()!=(m?9:6)) {fail("dimension/pair count");return;}
    double point[]={s==0?-.2:(s==1?-1.:2.),s==0?0.:(s==1?.1:-.1),2.,10.,37.5};
    for(int k=0;k<3;++k) if(h[k]->GetBinContent(h[k]->GetBin(point))!=(m?9:6)) {fail("pair coordinate or centrality");return;}
    for(Long64_t b=0;b<h[0]->GetNbins();++b)for(int k=1;k<3;++k)
      if(h[0]->GetBinContent(b)!=h[k]->GetBinContent(b)||h[0]->GetBinError(b)!=h[k]->GetBinError(b)) {fail("split/full mismatch");return;}
  }
  std::cout<<"PASS: 5D axes, SE=6 and ME=9 per species, CDF percentiles, selection cuts, persisted pools and exact split/full equality"<<std::endl;
  gSystem->Exit(0);
}
""".replace("SPLIT", str(split / "AnalysisResults.root"))
            .replace("DIRECT", str(direct / "AnalysisResults.root"))
            .replace("FT0C", str(ft0c / "AnalysisResults.root"))
        )
        p = subprocess.run(
            ["root", "-l", "-b", "-q", str(macro)], text=True, capture_output=True
        )
        print(p.stdout + p.stderr)
        if p.returncode:
            raise AssertionError("ROOT verification failed")
        print(
            "PASS: duplicate input, interrupted commit retry, malformed batch rollback and config mismatch rejection"
        )
        # Exercise the actual generation loop using a tiny deterministic AMPT substitute.
        # This tests 1000-event overwrite/commit ordering without spending days on physics generation.
        cfg["mix_depth"] = 2
        config.write_text(json.dumps(cfg))
        fake = tmp / "fake_ampt"
        fake.mkdir()
        real = Path("/home/mima/下载/ampt-v1_51-v2_51/Ampt-v1.51-v2.51")
        (fake / "input.ampt").write_bytes((real / "input.ampt").read_bytes())
        executable = fake / "ampt"
        executable.write_text(
            "#!/usr/bin/env python3\nfrom pathlib import Path\nimport sys\nseed=int(sys.stdin.readline())\nn=int(Path('input.ampt').read_text().splitlines()[8].split()[0])\nwith open('ana/ampt.dat','w') as f:\n for i in range(n):\n  f.write(f'{i+1} 1 2 2 1 1 0 1 0 1 0\\n211 10 0 0 .14 0 0 0 1\\n310 2 0 0 .5 0 0 0 1\\n')\nprint('seed',seed,'events',n)\n"
        )
        executable.chmod(0o755)
        fakecal = tmp / "fake_cal"
        fakeout = tmp / "fake_analysis"
        invoke(
            "calibrate",
            "--ampt-dir",
            fake,
            "--output",
            fakecal,
            "--events",
            1000,
            "--batch-size",
            1000,
            "--min-calibration-events",
            1000,
            *common,
        )
        invoke(
            "analyze",
            "--ampt-dir",
            fake,
            "--output",
            fakeout,
            "--calibration",
            fakecal / "centrality.root",
            "--events",
            2000,
            "--batch-size",
            1000,
            *common,
        )
        state = json.loads((fakeout / "state.json").read_text())
        assert (
            state["events_done"] == 2000
            and len(state["batches"]) == 2
            and state["pending"] is None
        )
        assert len({b["seed"] for b in state["batches"]}) == 2
        assert len((fakeout / "work/ana/ampt.dat").read_text().splitlines()) == 3000
        assert len(list((fakeout / "logs").glob("batch_*.log"))) == 2
        assert "Campaign complete" in invoke(
            "analyze",
            "--ampt-dir",
            fake,
            "--output",
            fakeout,
            "--calibration",
            fakecal / "centrality.root",
            "--events",
            2000,
            *common,
        )
        assert len(list((fakeout / "logs").glob("batch_*.log"))) == 2
        print(
            "PASS: 2 x 1000 generated events, distinct seeds, raw-file overwrite, checkpoint ordering and completed-run resume"
        )


if __name__ == "__main__":
    (HERE / "validation").mkdir(exist_ok=True)
    main()
