// 判断是不是等宽轴（故意不用 GetXbins()：不同 ROOT 版本它的返回类型不一样，
// 新版是 const TArrayD*、老版是 const Double_t*，直接用会编译不过）
bool IsUniformAxis(const TAxis *a) {
  const int n = a->GetNbins();
  if (n <= 1)
    return true;
  const double w0 = a->GetBinWidth(1);
  double tol = 1e-6 * (w0 < 0 ? -w0 : w0);
  if (tol <= 0)
    tol = 1e-12;
  for (int i = 2; i <= n; i++) {
    double d = a->GetBinWidth(i) - w0;
    if (d < 0)
      d = -d;
    if (d > tol)
      return false;
  }
  return true;
}

// ---------------------------------------------------------------------------
// 把 TH2D 转成 TH2F（保留 bin 结构 —— 含变宽 bin、内容、误差、轴标题、显示范围）
// 说明：TH2F 没有"从 TH1/TH2 构造"的构造函数（只有 TH2F(const TH2F&)），
//       所以必须自己按 bin 边缘重建，不能简单强转。
// ---------------------------------------------------------------------------
TH2F *ToTH2F(TH2 *h, const char *newname) {
  if (!h)
    return nullptr;
  const TAxis *xa = h->GetXaxis();
  const TAxis *ya = h->GetYaxis();
  const int nx = xa->GetNbins();
  const int ny = ya->GetNbins();
  if (nx <= 0 || ny <= 0)
    return nullptr;

  Double_t *xe = new Double_t[nx + 1];
  Double_t *ye = new Double_t[ny + 1];
  for (int i = 1; i <= nx; i++)
    xe[i - 1] = xa->GetBinLowEdge(i);
  xe[nx] = xa->GetBinUpEdge(nx);
  for (int j = 1; j <= ny; j++)
    ye[j - 1] = ya->GetBinLowEdge(j);
  ye[ny] = ya->GetBinUpEdge(ny);

  TH2F *out = nullptr;
  if (IsUniformAxis(xa) && IsUniformAxis(ya)) {
    // 两个轴都等宽：用等宽构造函数，保持等宽属性
    out = new TH2F(newname, h->GetTitle(),
                   nx, xa->GetXmin(), xa->GetXmax(),
                   ny, ya->GetXmin(), ya->GetXmax()); // TAxis 无论哪条轴都是 GetXmin/GetXmax
  } else {
    // 只要有变宽 bin，就用边缘数组（等宽那条轴传边缘也完全等价）
    out = new TH2F(newname, h->GetTitle(), nx, xe, ny, ye);
  }
  for (int i = 1; i <= nx; i++) {
    for (int j = 1; j <= ny; j++) {
      out->SetBinContent(i, j, h->GetBinContent(i, j));
      out->SetBinError(i, j, h->GetBinError(i, j));
    }
  }
  out->SetEntries(h->GetEntries());
  out->GetXaxis()->SetTitle(xa->GetTitle());
  out->GetYaxis()->SetTitle(ya->GetTitle());
  // 保留原来的显示范围（例如 pT>2GeV 是用 SetRange 设的，SetRangeUser 会把它清掉）
  if (xa->TestBit(TAxis::kAxisRange))
    out->GetXaxis()->SetRange(xa->GetFirst(), xa->GetLast());
  if (ya->TestBit(TAxis::kAxisRange))
    out->GetYaxis()->SetRange(ya->GetFirst(), ya->GetLast());

  delete[] xe;
  delete[] ye;
  return out;
}

void determineStampsthn() {
  /*
  int runs[] = {
      523142, ... (略)
  };
  */
  int runs[] = {
      544091, 544095, 544098, 544116, 544121, 544122, 544123, 544124};

  // int runs[] = {
  //     544116, 544122
  // };
  // int nRuns = 193;
  int nRuns = 8;
  TString name[] = {"Trigger", "K0Short", "Lambda", "AntiLambda", "Omega"};
  int nEffParticles = 4; // Eff_*.root 只有前 4 个（Trigger/K0Short/Lambda/AntiLambda）
  TString filename = "/798524MCLHC26h3";
  TString filepath = "/home/mima/下载/Macros/analysisresult/";
  filepath += filename;

  // pp 参考数据要换一套效率来源：
  //   Eff_<name>.root 里存的是 TH2D 的 hEfficiency<name> 与 hEfficiencyUncertainty<name>，
  //   而 CCDB 那边需要 TH2F，所以在下面转成 TH2F 再放进 list。
  // 想按路径自动判断的话，改成：
  //   bool ppref = filepath.Contains("ppref", TString::kIgnoreCase);
  bool ppref = 0;

  o2::ccdb::CcdbApi ccdb_api;
  ccdb_api.init("https://alice-ccdb.cern.ch");
  std::map<string, string> metadataRCT, headers;

  for (int ii = 0; ii < 1; ii++) {

    headers = ccdb_api.retrieveHeaders(Form("RCT/Info/RunInformation/%i", runs[ii]), metadataRCT, -1);
    int64_t tsSOR = atol(headers["SOR"].c_str());
    int64_t tsEOR = atol(headers["EOR"].c_str());

    cout << "Run " << runs[ii] << " SOR " << tsSOR << " EOR " << tsEOR << endl;

    cout << "Now performing dedicated object upload... please wait..." << endl;
    cout << "Opening file" << endl;

    cout << "create list" << endl;
    TList *list = new TList();

    if (ppref) {
      // ---------------- pp 参考：TH2D -> TH2F ----------------
      for (int ip = 0; ip < nEffParticles; ip++) {
        TFile *fileEff = new TFile(Form("%s/eff/Eff_%s.root", filepath.Data(), name[ip].Data()), "READ");
        if (!fileEff || fileEff->IsZombie()) {
          std::cerr << "[ERROR] 打不开 " << Form("%s/eff/Eff_%s.root", filepath.Data(), name[ip].Data()) << std::endl;
          continue;
        }

        TH2D *hEffD = (TH2D *)fileEff->Get(Form("hEfficiency%s", name[ip].Data()));
        TH2D *hErrD = (TH2D *)fileEff->Get(Form("hEfficiencyUncertainty%s", name[ip].Data()));
        if (!hEffD)
          std::cerr << "[ERROR] 没有 hEfficiency" << name[ip].Data() << std::endl;
        if (!hErrD)
          std::cerr << "[ERROR] 没有 hEfficiencyUncertainty" << name[ip].Data() << std::endl;

        if (hEffD) {
          TH2F *hEffF = ToTH2F(hEffD, Form("hEfficiency%s", name[ip].Data()));
          if (hEffF) {
            list->Add(hEffF);
            cout << "  [ppref] " << hEffD->GetName() << " (TH2D " << hEffD->GetNbinsX()
                 << "x" << hEffD->GetNbinsY() << ") -> " << hEffF->GetName()
                 << " (TH2F " << hEffF->GetNbinsX() << "x" << hEffF->GetNbinsY() << ")" << endl;
          }
        }
        if (hErrD) {
          TH2F *hErrF = ToTH2F(hErrD, Form("hEfficiencyUncertainty%s", name[ip].Data()));
          if (hErrF) {
            list->Add(hErrF);
            cout << "  [ppref] " << hErrD->GetName() << " (TH2D " << hErrD->GetNbinsX()
                 << "x" << hErrD->GetNbinsY() << ") -> " << hErrF->GetName()
                 << " (TH2F " << hErrF->GetNbinsX() << "x" << hErrF->GetNbinsY() << ")" << endl;
          }
        }
      }
    } else {
      // ---------------- 非 pp 参考：原来的 THnF 路径 ----------------
      TFile *fileTrigger = new TFile(Form("%s/eff/Eff_%s.root", filepath.Data(), name[0].Data()), "READ");
      TFile *fileK0Short = new TFile(Form("%s/eff/Eff_%s.root", filepath.Data(), name[1].Data()), "READ");
      TFile *fileLambda = new TFile(Form("%s/eff/Eff_%s.root", filepath.Data(), name[2].Data()), "READ");
      TFile *fileAntiLambda = new TFile(Form("%s/eff/Eff_%s.root", filepath.Data(), name[3].Data()), "READ");
      if (!fileTrigger) {
        std::cerr << "[ERROR] 无法从文件中获取fileTrigger" << std::endl;
      }

      // 获取源文件中的效率直方图对象
      // TH1F *hEfficiencyK0Short = (TH1F *)fileTrigger->Get("h-strange-correlation/hEventSelection");
      THnF *hEfficiencyTrigger = (THnF *)fileTrigger->Get("hEfficiencyTriggerMultVsPhi");
      THnF *hEfficiencyK0Short = (THnF *)fileK0Short->Get("hEfficiencyK0ShortMultVsPhi");
      THnF *hEfficiencyLambda = (THnF *)fileLambda->Get("hEfficiencyLambdaMultVsPhi");
      THnF *hEfficiencyAntiLambda = (THnF *)fileAntiLambda->Get("hEfficiencyAntiLambdaMultVsPhi");
      if (!hEfficiencyTrigger) {
        std::cerr << "[ERROR] 无法从文件中获取THnF直方图: hEfficiencyTriggerMultVsPhi;1" << std::endl;
      }
      // TH2F *hEfficiencyLambda = (TH2F *)fileLambda->Get("hEfficiencyLambda;1");
      // TH2F *hEfficiencyAntiLambda = (TH2F *)fileAntiLambda->Get("hEfficiencyAntiLambda;1");
      // cout<<"Opening root file..."<<endl;

      if (hEfficiencyTrigger)
        hEfficiencyTrigger->SetName("hEfficiencyTriggerMultVsPhi");
      if (hEfficiencyK0Short)
        hEfficiencyK0Short->SetName("hEfficiencyK0ShortMultVsPhi");
      if (hEfficiencyLambda)
        hEfficiencyLambda->SetName("hEfficiencyLambdaMultVsPhi");
      if (hEfficiencyAntiLambda)
        hEfficiencyAntiLambda->SetName("hEfficiencyAntiLambdaMultVsPhi");
      // hAccOmegaMinus->SetName("hAccOmegaMinus");

      if (hEfficiencyTrigger)
        list->Add(hEfficiencyTrigger);
      if (hEfficiencyK0Short)
        list->Add(hEfficiencyK0Short);
      if (hEfficiencyLambda)
        list->Add(hEfficiencyLambda);
      if (hEfficiencyAntiLambda)
        list->Add(hEfficiencyAntiLambda);
      // listHistograms->Add(fileREF);
      // listHistograms->Add(hAccK0s);
      // listHistograms->Add(hAccLambda);
      // listHistograms->Add(hAccXiMinus);
      // listHistograms->Add(hAccOmegaMinus);
    }

    cout << "Defining metadata for this run..." << endl;
    map<string, string> metadata; // can be empty
    // metadata.insert(std::pair{"ObjectType", "GFWWeights"});
    metadata.insert(std::pair{"Description", "hStrangeCorrelationEff 1sigma"});
    metadata.insert(std::pair{"Author", "jGeng"});

    if (list->GetEntries() == 0) {
      std::cerr << "[ERROR] list 是空的，跳过本次上传" << std::endl;
      continue;
    }
    TString whicheff = ppref ? "PPeff" : "pbpbeff";
    cout << "Attempting CCDB upload... (" << list->GetEntries() << " objects)" << endl;
    try {
      ccdb_api.storeAsTFileAny(list, Form("Users/j/jgeng/%s/%s", whicheff.Data(), filename.Data()), metadata, 1, 2524604400000);
    } catch (std::exception const &e) {
      LOG(fatal) << "Failed at CCDB submission!";
    }
    cout << "Finished with upload of run " << runs[ii] << " update! " << endl;
  }
  cout << "Done!" << endl;
}
