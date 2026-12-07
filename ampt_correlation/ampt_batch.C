// ROOT backend. Invoked by run_ampt.py; no O2 installation is needed.
#include "TCanvas.h"
#include "TDatabasePDG.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1D.h"
#include "TH2D.h"
#include "THn.h"
#include "TObjString.h"
#include "TParameter.h"
#include "TROOT.h"
#include "TSystem.h"
#include "TTree.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace amptcorr {
using Edges = std::vector<double>;
const std::array<std::string, 3> species{{"K0Short", "Lambda", "AntiLambda"}};
struct Job {
  std::string action, data, output, calibration, batch, digest, fingerprint, calibrationKey, mode, plots;
  std::array<Edges, 5> axes;
  double etaMax = 0.8, ftMin = -3.3, ftMax = -2.1, triggerMin = 8, triggerMax = 15;
  int mixDepth = 100, expected = -1, finalize = 0, minCalibration = 10000;
};
void require(bool ok, const std::string &msg) {
  if (!ok)
    throw std::runtime_error(msg);
}
Job readJob(const char *path) {
  std::ifstream in(path);
  require(bool(in), "Cannot open job file");
  Job j;
  std::string key;
  while (in >> key) {
    if (key == "action")
      in >> std::quoted(j.action);
    else if (key == "data")
      in >> std::quoted(j.data);
    else if (key == "output")
      in >> std::quoted(j.output);
    else if (key == "calibration")
      in >> std::quoted(j.calibration);
    else if (key == "batch")
      in >> std::quoted(j.batch);
    else if (key == "digest")
      in >> std::quoted(j.digest);
    else if (key == "fingerprint")
      in >> std::quoted(j.fingerprint);
    else if (key == "calibrationKey")
      in >> std::quoted(j.calibrationKey);
    else if (key == "mode")
      in >> std::quoted(j.mode);
    else if (key == "plots")
      in >> std::quoted(j.plots);
    else if (key == "etaMax")
      in >> j.etaMax;
    else if (key == "ftMin")
      in >> j.ftMin;
    else if (key == "ftMax")
      in >> j.ftMax;
    else if (key == "triggerMin")
      in >> j.triggerMin;
    else if (key == "triggerMax")
      in >> j.triggerMax;
    else if (key == "mixDepth")
      in >> j.mixDepth;
    else if (key == "expected")
      in >> j.expected;
    else if (key == "finalize")
      in >> j.finalize;
    else if (key == "minCalibration")
      in >> j.minCalibration;
    else if (key == "axis") {
      int i, n;
      in >> i >> n;
      require(i >= 0 && i < 5 && n >= 2, "Bad axis");
      j.axes[i].resize(n);
      for (auto &e : j.axes[i])
        in >> e;
    } else
      throw std::runtime_error("Unknown job key: " + key);
    require(bool(in), "Malformed job at " + key);
  }
  for (auto &a : j.axes) {
    require(a.size() >= 2, "Missing axis");
    for (size_t i = 1; i < a.size(); ++i)
      require(a[i] > a[i - 1], "Axis edges must increase");
  }
  require(j.etaMax > 0 && j.ftMin < j.ftMax && j.mixDepth > 0, "Bad selection");
  return j;
}
std::unique_ptr<TFile> openExisting(const std::string &name) {
  if (gSystem->AccessPathName(name.c_str()))
    return {};
  std::unique_ptr<TFile> f(TFile::Open(name.c_str(), "READ"));
  require(f && !f->IsZombie(), "Cannot open ROOT file: " + name);
  return f;
}
std::string readText(TFile *f, const char *key) {
  if (!f)
    return "";
  auto s = f->Get<TObjString>(key);
  return s ? s->GetString().Data() : "";
}
Long64_t readNumber(TFile *f, const char *key) {
  auto n = f ? f->Get<TParameter<Long64_t>>(key) : nullptr;
  return n ? n->GetVal() : 0;
}
std::map<std::string, std::string> readLedger(TFile *f) {
  std::istringstream s(readText(f, "batches"));
  std::map<std::string, std::string> result;
  std::string id, hash;
  while (s >> id >> hash)
    result[id] = hash;
  return result;
}
bool committed(const Job &j, const std::map<std::string, std::string> &ledger) {
  auto it = ledger.find(j.batch);
  if (it == ledger.end())
    return false;
  require(it->second == j.digest, "Batch ID reused with different data: " + j.batch);
  return true;
}
void writeMetadata(const Job &j, std::map<std::string, std::string> ledger, Long64_t events) {
  ledger[j.batch] = j.digest;
  std::ostringstream s;
  for (auto &entry : ledger)
    s << entry.first << ' ' << entry.second << '\n';
  TObjString(s.str().c_str()).Write("batches");
  TObjString(j.fingerprint.c_str()).Write("fingerprint");
  TObjString(j.calibrationKey.c_str()).Write("calibration_key");
  TParameter<Long64_t>("events", events).Write();
}
void checkFingerprint(TFile *f, const Job &j) {
  if (f)
    require(readText(f, "fingerprint") == j.fingerprint, "Configuration mismatch; use a new output directory");
}
TDirectory *directory(TDirectory *base, const std::string &path) {
  TDirectory *d = base;
  std::istringstream s(path);
  std::string part;
  while (std::getline(s, part, '/'))
    if (!part.empty()) {
      auto child = d->GetDirectory(part.c_str());
      if (!child)
        child = d->mkdir(part.c_str());
      require(child, "Cannot create ROOT directory");
      d = child;
    }
  return d;
}
void publish(std::unique_ptr<TFile> &out, const std::string &temp, const std::string &final) {
  out->Flush();
  require(!out->TestBit(TFile::kWriteError), "ROOT write error");
  out->Close();
  out.reset();
  require(gSystem->Rename(temp.c_str(), final.c_str()) == 0, "Atomic ROOT rename failed");
}
struct Particle {
  int id;
  double pt, eta, phi;
};
struct Event {
  int id = 0, ft0c = 0;
  double b = 0;
  std::vector<Particle> trigger;
  std::array<std::vector<Particle>, 3> assoc;
};
class Reader {
  std::ifstream in;
  const Job &j;
  Long64_t lineNo = 0;
  std::map<int, double> charges;
  double charge(int id) {
    auto it = charges.find(id);
    if (it != charges.end())
      return it->second;
    double result = 0;
    // AMPT's legacy codes: deuteron=42, di-Omega=3333 (see INVFLV).
    if (std::abs(id) == 42)
      result = id > 0 ? 3 : -3;
    else if (id == 3333)
      result = -6;
    else if (std::abs(static_cast<long long>(id)) >= 1000000000LL)
      result = ((std::abs(id) / 10000) % 1000) * (id < 0 ? -3 : 3);
    else {
      auto p = TDatabasePDG::Instance()->GetParticle(id);
      require(p, "Unknown PDG ID: " + std::to_string(id));
      result = p->Charge();
    }
    charges[id] = result;
    return result;
  }

public:
  explicit Reader(const Job &job) : in(job.data), j(job) { require(bool(in), "Cannot read " + j.data); }
  bool next(Event &ev, bool select) {
    ev = Event{};
    std::string line, extra;
    while (std::getline(in, line)) {
      ++lineNo;
      if (line.find_first_not_of(" \t\r") != std::string::npos)
        break;
    }
    if (!in) {
      require(in.eof(), "Input I/O failure");
      return false;
    }
    int run, n, npp, npt, nesp, ninesp, nest, ncoll;
    double plane;
    std::istringstream head(line);
    require(bool(head >> ev.id >> run >> n >> ev.b >> npp >> npt >> nesp >> ninesp >> nest >> ncoll >> plane) && !(head >> extra), "Expected 11-column header at line " + std::to_string(lineNo));
    require(n >= 0 && n <= 2000000 && std::isfinite(ev.b) && ev.b >= 0, "Invalid event header");
    for (int i = 0; i < n; ++i) {
      require(bool(std::getline(in, line)), "Truncated event " + std::to_string(ev.id));
      ++lineNo;
      int id;
      double px, py, pz, m, x, y, z, t;
      std::istringstream row(line);
      require(bool(row >> id >> px >> py >> pz >> m >> x >> y >> z >> t) && !(row >> extra), "Expected 9-column particle at line " + std::to_string(lineNo));
      require(std::isfinite(px) && std::isfinite(py) && std::isfinite(pz) && std::isfinite(m) && std::isfinite(x) && std::isfinite(y) && std::isfinite(z) && std::isfinite(t), "Non-finite particle");
      double pt = std::hypot(px, py);
      if (pt == 0)
        continue;
      double eta = std::asinh(pz / pt);
      // No charge information is needed outside both detector windows.
      if (!(eta > j.ftMin && eta < j.ftMax) && !(select && std::abs(eta) < j.etaMax))
        continue;
      const double q = charge(id);
      if (q != 0 && eta > j.ftMin && eta < j.ftMax)
        ++ev.ft0c;
      if (!select || std::abs(eta) >= j.etaMax)
        continue;
      Particle p{id, pt, eta, std::atan2(py, px)};
      // Inclusive charged hadrons; electrons and muons are not hadrons.
      if (q != 0 && std::abs(id) > 100 && pt >= j.triggerMin && pt < j.triggerMax && pt >= j.axes[3].front() && pt < j.axes[3].back())
        ev.trigger.push_back(p);
      int s = id == 310 ? 0 : (id == 3122 ? 1 : (id == -3122 ? 2 : -1));
      if (s >= 0 && pt >= j.axes[2].front() && pt < j.axes[2].back())
        ev.assoc[s].push_back(p);
    }
    return true;
  }
};
struct Sample {
  double b;
  int ft0c;
};
std::vector<Sample> readSamples(TFile *f) {
  std::vector<Sample> result;
  if (!f)
    return result;
  auto tree = f->Get<TTree>("samples");
  require(tree, "Missing calibration samples");
  Sample p;
  tree->SetBranchAddress("b", &p.b);
  tree->SetBranchAddress("ft0c", &p.ft0c);
  result.reserve(tree->GetEntries());
  for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
    tree->GetEntry(i);
    result.push_back(p);
  }
  tree->ResetBranchAddresses();
  return result;
}
struct Calibration {
  std::vector<double> b;
  std::vector<int> ft0c;
  explicit Calibration(const std::vector<Sample> &samples) {
    for (auto &s : samples) {
      b.push_back(s.b);
      ft0c.push_back(s.ft0c);
    }
    require(!b.empty(), "Empty calibration");
    std::sort(b.begin(), b.end());
    std::sort(ft0c.begin(), ft0c.end());
  }
  template <class T>
  static double percentile(const std::vector<T> &v, T value, bool descending) {
    auto lo = std::lower_bound(v.begin(), v.end(), value), hi = std::upper_bound(v.begin(), v.end(), value);
    double mid = 0.5 * (double(lo - v.begin()) + double(hi - v.begin()));
    double c = 100 * (descending ? (v.size() - mid) : mid) / v.size();
    return std::max(0., std::min(std::nextafter(100., 0.), c));
  }
  double get(const Event &e, const std::string &mode) const {
    return mode == "b" ? percentile(b, e.b, false) : percentile(ft0c, e.ft0c, true);
  }
};
void calibrate(const Job &j) {
  auto old = openExisting(j.output);
  checkFingerprint(old.get(), j);
  auto ledger = readLedger(old.get());
  if (committed(j, ledger)) {
    std::cout << "Already committed " << j.batch << std::endl;
    return;
  }
  require(!readNumber(old.get(), "finalized"), "Calibration is frozen; use a new calibration output");
  auto samples = readSamples(old.get());
  size_t before = samples.size();
  if (j.action == "calibrate") {
    Reader reader(j);
    Event ev;
    while (reader.next(ev, false))
      samples.push_back({ev.b, ev.ft0c});
  }
  Long64_t added = samples.size() - before;
  if (j.expected >= 0)
    require(added == j.expected, "Event count mismatch: expected " + std::to_string(j.expected) + ", read " + std::to_string(added));
  if (j.finalize)
    require(samples.size() >= size_t(j.minCalibration), "Not enough calibration events");
  std::string temp = j.output + ".tmp";
  std::unique_ptr<TFile> out(TFile::Open(temp.c_str(), "RECREATE"));
  require(out && !out->IsZombie(), "Cannot create calibration");
  {
    Sample s;
    TTree tree("samples", "Accepted AMPT events: geometry and FT0C charged count");
    tree.Branch("b", &s.b, "b/D");
    tree.Branch("ft0c", &s.ft0c, "ft0c/I");
    TH1D hb("hB", ";b (fm);events", 500, 0, 25);
    TH1D hm("hFT0C", ";FT0C charged multiplicity;events", 5001, -.5, 5000.5);
    TH2D response("hFT0CVsB", ";b (fm);FT0C charged multiplicity", 250, 0, 25, 1000, -.5, 9999.5);
    for (auto &p : samples) {
      s = p;
      tree.Fill();
      hb.Fill(s.b);
      hm.Fill(s.ft0c);
      response.Fill(s.b, s.ft0c);
    }
    tree.Write();
    hb.Write();
    hm.Write();
    response.Write();
    if (!samples.empty()) {
      Calibration c(samples);
      TGraph gb, gf;
      gb.SetName("gBCentrality");
      gf.SetName("gFT0CCentrality");
      gb.SetTitle("b empirical CDF; b (fm);centrality (%)");
      gf.SetTitle("FT0C reverse empirical CDF;charged multiplicity;centrality (%)");
      for (size_t i = 0; i < c.b.size(); ++i)
        if (i == 0 || c.b[i] != c.b[i - 1])
          gb.SetPoint(gb.GetN(), c.b[i], Calibration::percentile(c.b, c.b[i], false));
      for (size_t i = 0; i < c.ft0c.size(); ++i)
        if (i == 0 || c.ft0c[i] != c.ft0c[i - 1])
          gf.SetPoint(gf.GetN(), c.ft0c[i], Calibration::percentile(c.ft0c, c.ft0c[i], true));
      gb.Write();
      gf.Write();
    }
    TParameter<Long64_t>("finalized", j.finalize).Write();
    TObjString("FT0C generator-level charged multiplicity CDF; no detector response or CCDB calibration. Ties use midrank.").Write("definition");
    writeMetadata(j, ledger, samples.size());
  }
  publish(out, temp, j.output);
  std::cout << "Calibration: +" << added << ", total " << samples.size() << ", frozen=" << j.finalize << std::endl;
}
int bin(const Edges &e, double x) {
  if (x < e.front() || x >= e.back())
    return -1;
  return std::upper_bound(e.begin(), e.end(), x) - e.begin() - 1;
}
using Pool = std::map<int, std::deque<Event>>;
void readPool(TFile *f, Pool &pool) {
  if (!f)
    return;
  auto tree = f->Get<TTree>("mixing_pool");
  require(tree, "Missing persisted mixing pool");
  int key;
  std::vector<int> *ids = nullptr;
  std::vector<double> *pts = nullptr;
  std::vector<double> *etas = nullptr;
  std::vector<double> *phis = nullptr;
  tree->SetBranchAddress("key", &key);
  tree->SetBranchAddress("pid", &ids);
  tree->SetBranchAddress("pt", &pts);
  tree->SetBranchAddress("eta", &etas);
  tree->SetBranchAddress("phi", &phis);
  for (Long64_t i = 0; i < tree->GetEntries(); ++i) {
    tree->GetEntry(i);
    Event ev;
    require(ids->size() == pts->size() && ids->size() == etas->size() && ids->size() == phis->size(), "Corrupt pool");
    for (size_t p = 0; p < ids->size(); ++p) {
      int id = ids->at(p), s = id == 310 ? 0 : (id == 3122 ? 1 : 2);
      ev.assoc[s].push_back({id, pts->at(p), etas->at(p), phis->at(p)});
    }
    pool[key].push_back(std::move(ev));
  }
  tree->ResetBranchAddresses();
  delete ids;
  delete pts;
  delete etas;
  delete phis;
}
void writePool(const Pool &pool) {
  int key;
  std::vector<int> ids;
  std::vector<double> pts, etas, phis;
  TTree tree("mixing_pool", "Previous associated particles, including empty events, in chronological order");
  tree.Branch("key", &key);
  tree.Branch("pid", &ids);
  tree.Branch("pt", &pts);
  tree.Branch("eta", &etas);
  tree.Branch("phi", &phis);
  for (auto &entry : pool) {
    key = entry.first;
    for (auto &e : entry.second) {
      ids.clear();
      pts.clear();
      etas.clear();
      phis.clear();
      for (auto &list : e.assoc)
        for (auto &p : list) {
          ids.push_back(p.id);
          pts.push_back(p.pt);
          etas.push_back(p.eta);
          phis.push_back(p.phi);
        }
      tree.Fill();
    }
  }
  tree.Write();
}
THnF *createHistogram(const Job &j, const std::string &name) {
  int n[5];
  double lo[5], hi[5];
  for (int a = 0; a < 5; ++a) {
    n[a] = j.axes[a].size() - 1;
    lo[a] = j.axes[a].front();
    hi[a] = j.axes[a].back();
  }
  auto h = new THnF(name.c_str(), "", 5, n, lo, hi);
  const char *titles[] = {"#Delta#varphi", "#Delta#eta", "#it{p}_{T}^{assoc} (GeV/c)", "#it{p}_{T}^{trigger} (GeV/c)", "centrality percentile"};
  for (int a = 0; a < 5; ++a) {
    h->SetBinEdges(a, j.axes[a].data());
    h->GetAxis(a)->SetTitle(titles[a]);
  }
  h->Sumw2();
  return h;
}
void fillPairs(THnF *h, const std::vector<Particle> &triggers, const std::vector<Particle> &assocs, double cent, const Job &j) {
  const double pi = std::acos(-1.0), period = 2 * pi;
  for (auto &t : triggers)
    for (auto &a : assocs) {
      double dphi = t.phi - a.phi;
      while (dphi < j.axes[0].front())
        dphi += period;
      while (dphi >= j.axes[0].front() + period)
        dphi -= period;
      double point[] = {dphi, t.eta - a.eta, a.pt, t.pt, cent};
      bool inside = true;
      for (int i = 0; i < 5; ++i)
        inside = inside && bin(j.axes[i], point[i]) >= 0;
      if (inside)
        h->Fill(point, 1.0);
    }
}
void drawPlots(const Job &j, const std::array<std::array<std::unique_ptr<THnF>, 3>, 2> &hist) {
  if (j.plots.empty())
    return;
  gSystem->mkdir(j.plots.c_str(), true);
  for (int s = 0; s < 3; ++s) {
    TCanvas canvas("correlations", "Raw pair counts integrated over pT and centrality", 1200, 500);
    canvas.Divide(2, 1);
    std::array<std::unique_ptr<TH2D>, 2> projected;
    for (int m = 0; m < 2; ++m) {
      projected[m].reset(hist[m][s]->Projection(1, 0));
      projected[m]->SetTitle((species[s] + (m ? " mixed event (raw)" : " same event (raw)")).c_str());
      canvas.cd(m + 1);
      projected[m]->Draw("COLZ");
    }
    canvas.SaveAs((j.plots + "/" + species[s] + ".png").c_str());
  }
}
void analyze(const Job &j) {
  require(j.mode == "b" || j.mode == "ft0c", "Centrality must be b or ft0c");
  auto cal = openExisting(j.calibration);
  require(bool(cal), "Calibration file does not exist");
  require(readNumber(cal.get(), "finalized") == 1, "Freeze calibration before analyzing");
  require(readText(cal.get(), "calibration_key") == j.calibrationKey, "Calibration physics/FT0C definition mismatch");
  Calibration c(readSamples(cal.get()));
  auto old = openExisting(j.output);
  checkFingerprint(old.get(), j);
  auto ledger = readLedger(old.get());
  if (committed(j, ledger)) {
    std::cout << "Already committed " << j.batch << std::endl;
    return;
  }
  Pool pool;
  readPool(old.get(), pool);
  std::array<std::array<std::unique_ptr<THnF>, 3>, 2> hist;
  const std::string base = "h-strange-correlation";
  for (int m = 0; m < 2; ++m)
    for (int s = 0; s < 3; ++s) {
      std::string path = base + (m ? "/mixedEvent/Signal/" : "/sameEvent/Signal/") + species[s];
      auto prev = old ? old->Get<THnF>(path.c_str()) : nullptr;
      require(!old || prev, "Missing correlation histogram: " + path);
      hist[m][s].reset(prev ? static_cast<THnF *>(prev->Clone()) : createHistogram(j, species[s]));
      for (int a = 0; a < 5; ++a) {
        require(hist[m][s]->GetAxis(a)->GetNbins() == int(j.axes[a].size() - 1), "Axis mismatch");
        for (size_t k = 0; k < j.axes[a].size(); ++k)
          require(std::abs(hist[m][s]->GetAxis(a)->GetBinLowEdge(k + 1) - j.axes[a][k]) < 1e-10, "Axis edges mismatch");
      }
    }
  std::unique_ptr<TH1D> events, partners;
  std::unique_ptr<TH2D> triggers;
  if (old) {
    auto e = old->Get<TH1D>((base + "/QA/hCentrality").c_str());
    auto p = old->Get<TH1D>((base + "/QA/hMixPartners").c_str());
    auto t = old->Get<TH2D>((base + "/QA/hTriggers").c_str());
    require(e && p && t, "Missing QA");
    events.reset(static_cast<TH1D *>(e->Clone()));
    partners.reset(static_cast<TH1D *>(p->Clone()));
    triggers.reset(static_cast<TH2D *>(t->Clone()));
  } else {
    events.reset(new TH1D("hCentrality", ";centrality (%);events", j.axes[4].size() - 1, j.axes[4].data()));
    partners.reset(new TH1D("hMixPartners", ";number of previous events mixed;events", j.mixDepth + 1, -.5, j.mixDepth + .5));
    triggers.reset(new TH2D("hTriggers", ";trigger pT (GeV/c);centrality (%)", j.axes[3].size() - 1, j.axes[3].data(), j.axes[4].size() - 1, j.axes[4].data()));
  }
  events->SetDirectory(nullptr);
  partners->SetDirectory(nullptr);
  triggers->SetDirectory(nullptr);
  Reader reader(j);
  Event ev;
  Long64_t count = 0;
  while (reader.next(ev, true)) {
    ++count;
    double cent = c.get(ev, j.mode);
    int cb = bin(j.axes[4], cent);
    require(cb >= 0, "Event outside centrality axis");
    events->Fill(cent);
    for (auto &t : ev.trigger)
      triggers->Fill(t.pt, cent);
    auto &q = pool[cb];
    partners->Fill(q.size());
    for (int s = 0; s < 3; ++s) {
      fillPairs(hist[0][s].get(), ev.trigger, ev.assoc[s], cent, j);
      for (auto &prev : q)
        fillPairs(hist[1][s].get(), ev.trigger, prev.assoc[s], cent, j);
    }
    // Include events without triggers/V0s to avoid conditioning the pool on a rare particle.
    ev.trigger.clear();
    q.push_back(std::move(ev));
    while (int(q.size()) > j.mixDepth)
      q.pop_front();
  }
  if (j.expected >= 0)
    require(count == j.expected, "Event count mismatch");
  Long64_t total = readNumber(old.get(), "events") + count;
  std::string temp = j.output + ".tmp";
  std::unique_ptr<TFile> out(TFile::Open(temp.c_str(), "RECREATE"));
  require(out && !out->IsZombie(), "Cannot create histogram checkpoint");
  for (int m = 0; m < 2; ++m) {
    auto d = directory(out.get(), base + (m ? "/mixedEvent/Signal" : "/sameEvent/Signal"));
    d->cd();
    for (auto &h : hist[m])
      h->Write();
  }
  directory(out.get(), base + "/QA")->cd();
  events->Write();
  partners->Write();
  triggers->Write();
  out->cd();
  writePool(pool);
  writeMetadata(j, ledger, total);
  TObjString(j.mode.c_str()).Write("centrality_mode");
  TObjString("Inclusive generator-level particles; |eta|<0.8 (configurable); raw unit-weight SE and ME counts. No efficiency, primary, daughter or detector cuts.").Write("definition");
  // Preserve full, untrimmed axes for downstream macros that read axes/hMultAxis.
  const char *axisNames[] = {"hDeltaPhiAxis", "hDeltaEtaAxis", "hPtAssocAxis", "hPtTriggerAxis", "hMultAxis"};
  directory(out.get(), base + "/axes")->cd();
  for (int a = 0; a < 5; ++a) {
    TH1D h(axisNames[a], "", j.axes[a].size() - 1, j.axes[a].data());
    h.Write();
  }
  out->cd();
  publish(out, temp, j.output);
  drawPlots(j, hist);
  std::cout << "Committed " << j.batch << ": +" << count << " events; total=" << total << std::endl;
}
} // namespace amptcorr
void ampt_batch(const char *jobFile) {
  gROOT->SetBatch(true);
  TH1::AddDirectory(false);
  try {
    auto j = amptcorr::readJob(jobFile);
    if (j.action == "calibrate" || j.action == "finalize")
      amptcorr::calibrate(j);
    else if (j.action == "analyze")
      amptcorr::analyze(j);
    else
      throw std::runtime_error("Unknown action");
    gSystem->Exit(0);
  } catch (const std::exception &e) {
    std::cerr << "AMPT ANALYSIS ERROR: " << e.what() << std::endl;
    gSystem->Exit(1);
  }
}
