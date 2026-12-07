#include "Plotter.h"
#include "TFile.h"
#include "TMath.h"
#include "TSystem.h"
#include <iostream>
#include <utility>

TH1F *GetBackgroundHist(TH1F *hist);
TH1F *GetBackgroundLongRange(TH1F *hist, TH2F *hist2d);
TH1F *GetBackgroundFlow(TH1F *hist, Int_t part, Double_t meanPtTrigg, Double_t ptAssoc, TFile *fileFlow, TFile *fileFlow_v3, Bool_t include_v3);
void getflowhadron(TFile *fileflow, TFile *fileflowAtlas, int Vn, Int_t multclass, int particleType);
std::pair<TGraphAsymmErrors *, TH1F *> getflowhist(TFile *fileflow, float pt, int Vn, Int_t multclass, int particleType);
std::pair<double, double> GetZYAMFromDeltaPhi(TH1F *h, double xlo = 0.8, double xhi = 2.0, double v2 = 0., double v3 = 0.);
TGraph *MakeFlowErrorBand(TF1 *flow, double sigB, double sigV2, double sigV3,
                          int nPts = 120, Color_t color = kRed, double alpha = 0.20,
                          bool correlated = false);
std::pair<double, double> GetTriggerWeightedFlow(TH1 *histTriggers, const std::pair<TGraphAsymmErrors *, TH1F *> &gPair,
                                                 double ptLo = 8., double ptHi = 15., bool takeAverage = true);
TF1 *GetFlowBaselineFromEtaGap(TH2D *h2d, const char *funcName = "flowEtaGap", double etaLo = 1.0, double etaHi = 1.4, double etaRange = 0.4, float v2 = 0, float v3 = 0, Float_t nTrigg = 1, TH1D **projOut = nullptr);
Double_t flowFunc(Double_t *x, Double_t *par);
Double_t SignalAndFlowFunc(Double_t *x, Double_t *par);

void CalculateYieldFit(Int_t part = 0, Int_t ptTriggBin = 2, Int_t multClass = 1, Int_t bckg = 0, Int_t itype = 0, bool closuretest = false, TString resultfolder = "26.3.16pbpbCorr_k0s635214") {
  int isPPRef = resultfolder.Contains("ppref", TString::kIgnoreCase) ? 1 : 0;
  std::regex re(R"(id(\d{5}))");
  std::smatch match;
  std::string idStr = "";
  std::string ct = "";
  std::string str = resultfolder.Data();
  if (std::regex_search(str, match, re))
    idStr = "_" + match[0];
  if (closuretest)
    ct = "_ct";
  // idStr = "_Anits1";
  TString multOrcent[] = {"Multiplicity", "Centrality"};
  bool doFeedDownCorrection = false;
  bool useZYAM = true;
  // part 0 for K0s, 1 for Lambdas , 2 for Cascades and 3 for Omegas.
  Int_t ifolder = 0;
  Int_t particleType = part;
  // if (part == 2)
  //   particleType = 3;
  // if (part == 3)
  //   particleType = 5;
  // if (part == 4)
  //   particleType = 7;
  Float_t ptRanges[] = {1, 8};
  TString variationTypes[] = {"Default", "K0Loose", "K0Tight", "MassTight", "MassLoose", "PVAcceptanceTight", "TPCcrossedRowsTriggerTight", "TPCcrossedRowsAssociatedTight", "TriggDCATight", "TPCPIDTight", "TPCPIDLoose", "UESubtraction", "DeltaEtaTight", "MaterialBudget"};
  TString name[] = {"K0Short", "Lambda", "AntiLambda", "XiMinus", "XiPlus", "OmegaMinus", "OmegaPlus", "Pion"};
  TString finalNames[] = {"K_{S}^{0}", "(#Lambda+#bar{#Lambda})", "(#Xi^{+}+#Xi^{-})", "(#Omega^{+}+#Omega^{-})", "#pi^{+}+#pi^{-}"};
  TString nameSave[] = {"K0s", "Lambda", "Xi", "Omega", "Pion"};
  // TString multiplicityNames[]={"MB","0_0.01Mult","0.01_1Mult","1_10Mult","10_20Mult","20_30Mult","30_40Mult","40_50Mult","50_70Mult","70_100Mult"};
  TString multiplicityNames[] = {"MB", "0_5Mult", "5_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  TString multiplicityPave[] = {"MB", "0-5%", "5-10%", "10-20%", "20-30%", "30-40%", "40-50%", "50-70%", "70-100%"};
  TString nameBackground[] = {"flat", "long_range", "flow_modulation_v2", "flow_modulation_v3"};
  Double_t etaRange = 1.2;
  Double_t etaGapLow = 1;
  Double_t etaGapHigh = 1.4;
  double nearwidth = 1;
  double awaywidth = 1.2;
  if (itype == 12)
    etaRange = 1.05;
  Double_t scaleFactor = 1;

  TFile *sfileFlow = new TFile("../analysisresult/flow/strange.root");
  TFile *hfileFlow = new TFile("../analysisresult/flow/hadron.root");
  TFile *hfileFlowAtlas = new TFile("../analysisresult/flow/hadronAtlas.root");
  TFile *fitedflow = new TFile("/home/mima/下载/Macros/analysisresult/flow/fitflow.root", "recreate");
  // getflowhist 现在返回 pair<图, 误差直方图>，必须解包
  const auto sfv2Pair = getflowhist(sfileFlow, 1, 2, multClass, part);
  const auto sfv3Pair = getflowhist(sfileFlow, 1, 3, multClass, part);
  const auto hfv2Pair = getflowhist(hfileFlowAtlas, 1, 2, multClass, -1);
  const auto hfv3Pair = getflowhist(hfileFlowAtlas, 1, 3, multClass, -1);

  getflowhadron(hfileFlow, hfileFlowAtlas, 2, multClass, 2);
  getflowhadron(hfileFlow, hfileFlowAtlas, 3, multClass, 2);
  if (!sfv2Pair.first || !sfv3Pair.first) {
    std::cerr << "[flow] 缺少 v2/v3 的流数据（K0s/hadron，centrality "
              << multiplicityPave[multClass].Data() << "），本中心度不做 flow 修正" << std::endl;
    return;
  }
  TFile *fFile[3];
  TFile *fFile2[3];
  TString InvMassRanges[] = {"Signal", "LeftBg", "RightBg"};
  // TString InvMassRanges[] = {"p"};
  Int_t nFile = sizeof(InvMassRanges) / sizeof(TString);

  for (Int_t i = 0; i < nFile; i++) {
    fFile[i] = new TFile(Form("../analysisresult/%s/MixCorrected/%s/%s/MixCorrected%s_%s_%s_%s.root",
                              resultfolder.Data(), name[particleType].Data(), variationTypes[itype].Data(),
                              ct.c_str(), InvMassRanges[i].Data(), name[particleType].Data(), multiplicityNames[multClass].Data()));
    if (part > 0 && part < 4)
      fFile2[i] = new TFile(Form("../analysisresult/%s/MixCorrected/%s/%s/MixCorrected%s_%s_%s_%s.root",
                                 resultfolder.Data(), name[particleType + 1].Data(), variationTypes[itype].Data(),
                                 ct.c_str(), InvMassRanges[i].Data(), name[particleType + 1].Data(), multiplicityNames[multClass].Data()));
  }
  TFile *fFileTrigger = new TFile(Form("../analysisresult/%s/AnalysisResults.root", resultfolder.Data()));
  TH2F *histTriggers;
  THnF *histTriggersn;
  TH1F *histPvz;
  // 读取文件
  if (part <= 2) {
    if (itype == 0 || itype == 5 || itype > 10) {
      if (closuretest) {
        std::cout << "Closure test mode: mc" << std::endl;
        histTriggersn = (THnF *)fFileTrigger->Get(Form("h-strange-correlation%s/ClosureTest/hTrigger", idStr.c_str()));
        Plotter::SetFullRange(histTriggersn);
        histTriggers = (TH2F *)histTriggersn->Projection(2, 0);
        histTriggers->SetName(Form("hTrigger_%s", multiplicityNames[multClass].Data()));
      } else
        histTriggers = (TH2F *)fFileTrigger->Get(Form("h-strange-correlation%s/sameEvent/TriggerParticlesV0", idStr.c_str()));
    } else {
      histTriggers = (TH2F *)fFileTrigger->Get(Form("h-strange-correlation%s_%s/sameEvent/TriggerParticlesV0", idStr.c_str(), variationTypes[itype].Data()));
    }
  } else if (part < 4)
    histTriggers = (TH2F *)fFileTrigger->Get(Form("h-strange-correlation%s/sameEvent/TriggerParticlesCascade", idStr.c_str()));
  else
    histTriggers = (TH2F *)fFileTrigger->Get(Form("h-strange-correlation%s/sameEvent/TriggerParticlesPion", idStr.c_str()));
  // 计算scale因子
  if (itype == 5) {
    histPvz = (TH1F *)fFileTrigger->Get(Form("h-strange-correlation%s/EventQA/hPvz", idStr.c_str()));
    scaleFactor = histPvz->Integral(histPvz->FindBin(-8 + 1e-5f), histPvz->FindBin(8 - 1e-5f)) / histPvz->Integral(histPvz->FindBin(-10 + 1e-5f), histPvz->FindBin(10 - 1e-5f));
  }
  if (itype == 12)
    scaleFactor = 1.1 / 1.05;

  Double_t ptTriggBins[] = {8, 15};
  if (multClass > 0) {
    histTriggers->GetYaxis()->SetRange(multClass, multClass);
  } else {
    histTriggers->GetYaxis()->SetRange(1, histTriggers->GetYaxis()->GetNbins());
  }
  TH1F *hist1DTriggers = (TH1F *)histTriggers->ProjectionX();
  hist1DTriggers->SetName(Form("hTrigger1D_%s", multiplicityNames[multClass].Data()));
  Float_t nTrigg = 1;
  double nTriggErr = 0.;

  auto [triggerV2, triggerV2Error] = GetTriggerWeightedFlow(hist1DTriggers, hfv2Pair, ptTriggBins[0], ptTriggBins[1], false);
  auto [triggerV3, triggerV3Error] = GetTriggerWeightedFlow(hist1DTriggers, hfv3Pair, ptTriggBins[0], ptTriggBins[1], false);

  fFileTrigger = new TFile(Form("../analysisresult/%s/AnalysisResults.root", resultfolder.Data()));
  TH1C *axes[2] = {(TH1C *)fFileTrigger->Get(Form("h-strange-correlation%s/axes/hPtAssocAxis", idStr.c_str())),
                   (TH1C *)fFileTrigger->Get(Form("h-strange-correlation%s/axes/hPtTriggerAxis", idStr.c_str()))};
  if (!axes[1]) {
    std::cerr << "Error: Trigger axis not found!" << std::endl;
    return;
  }

  TAxis *axisPtasso = axes[0]->GetXaxis();
  TAxis *axisPtTrig = axes[1]->GetXaxis();
  int ptassonbin[] = {axisPtasso->FindBin(ptRanges[0]), axisPtasso->FindBin(ptRanges[1])};
  Int_t ptTriggBinedge[] = {axisPtTrig->FindBin(ptTriggBins[0]), axisPtTrig->FindBin(ptTriggBins[1])};
  ptTriggBin = ptTriggBinedge[0];
  std::cout << "关联粒子pT区间：" << ptassonbin[0] << " - " << ptassonbin[1] << std::endl;
  std::cout << "触发粒子pT区间：" << ptTriggBinedge[0] << " - " << ptTriggBinedge[1] << std::endl;
  // 用 hist1DTriggers 自己的轴取 bin（和原直方图的 bin 号不一定一致）
  nTrigg = hist1DTriggers->IntegralAndError(hist1DTriggers->GetXaxis()->FindBin(ptTriggBins[0]),
                                            hist1DTriggers->GetXaxis()->FindBin(ptTriggBins[1]) - 1e-5f, nTriggErr);
  std::cout << "  nTrigg(pT " << ptTriggBins[0] << "-" << ptTriggBins[1] << ") = " << nTrigg
            << "  [hist1DTriggers: " << hist1DTriggers->GetNbinsX() << " bins, "
            << hist1DTriggers->GetXaxis()->GetXmin() << ".." << hist1DTriggers->GetXaxis()->GetXmax() << "]" << std::endl;
  const Int_t nPtBins = 9;
  const Int_t largenPtBins = 9;
  Double_t ptBins[] = {1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 8};
  TH2D *fHistCorrected[largenPtBins][3];
  // 必须初始化：否则一旦某次循环提前 continue，后面的槽位就是野指针
  TH1F *fHistCorrectedProjection[largenPtBins] = {nullptr};
  TH2F *fHistMeasureLambda[largenPtBins];
  TH1F *fHistSecondProjection[largenPtBins];
  TH1F *fHistMeasureProjection[largenPtBins];
  TH1F *fHistBckg[largenPtBins];
  TH1F *fHistMeasureBckg[largenPtBins];
  TH1F *fHistSecondBckg[largenPtBins];
  TH2F *fHistFeedDown[largenPtBins];
  Double_t yield_UE[largenPtBins];
  Double_t yield_UE_error[largenPtBins];
  Double_t yields[2][largenPtBins];
  Double_t yields_err[2][largenPtBins];
  Double_t yieldsMeasure[largenPtBins];
  Double_t yieldsMeasure_err[largenPtBins];
  Double_t yieldsSecond[largenPtBins];
  Double_t yieldsSecond_err[largenPtBins];
  Double_t yieldsMeasureNear[largenPtBins];
  Double_t yieldsMeasureNear_err[largenPtBins];
  Double_t yieldsSecondNear[largenPtBins];
  Double_t yieldsSecondNear_err[largenPtBins];
  Double_t yieldsMeasureAway[largenPtBins];
  Double_t yieldsMeasureAway_err[largenPtBins];
  Double_t yieldsSecondAway[largenPtBins];
  Double_t yieldsSecondAway_err[largenPtBins];
  Double_t yieldsMeasureUE[largenPtBins];
  Double_t yieldsMeasureUE_err[largenPtBins];
  Double_t yieldsSecondUE[largenPtBins];
  Double_t yieldsSecondUE_err[largenPtBins];

  TH1D *fHistNear = new TH1D("fHistNear", "", nPtBins, ptBins);
  TH1D *fHistAway = new TH1D("fHistAway", "", nPtBins, ptBins);
  TH1D *fHistUE = new TH1D("fHistUE", "", nPtBins, ptBins);
  TH1D *fHistMeasure = new TH1D("fHistMeasure", "", nPtBins, ptBins);
  TH1D *fHistSecond = new TH1D("fHistSecond", "", nPtBins, ptBins);
  TH1D *fHistSecondNear = new TH1D("fHistSecondNear", "", nPtBins, ptBins);
  TH1D *fHistSecondAway = new TH1D("fHistSecondAway", "", nPtBins, ptBins);
  TH1D *fHistSecondUE = new TH1D("fHistSecondUE", "", nPtBins, ptBins);
  TH1D *fHistMeasureNear = new TH1D("fHistMeasureNear", "", nPtBins, ptBins);
  TH1D *fHistMeasureAway = new TH1D("fHistMeasureAway", "", nPtBins, ptBins);
  TH1D *fHistMeasureUE = new TH1D("fHistMeasureUE", "", nPtBins, ptBins);

  TFile *fFileNew = TFile::Open(Form("../analysisresult/%s/Yields/%s/%s/Yields%s_%s_%s_fullrangePeak_11_%s_ptTrigg%d.root",
                                     resultfolder.Data(), nameSave[part].Data(), variationTypes[itype].Data(),
                                     ct.c_str(), nameSave[part].Data(), multiplicityNames[multClass].Data(), nameBackground[bckg].Data(), ptTriggBin),
                                "RECREATE");
  if (!fFileNew || fFileNew->IsZombie()) {
    std::cerr << "Error: 打不开输出文件 " << Form("../analysisresult/%s/Yields/%s/%s/", resultfolder.Data(), nameSave[part].Data(), variationTypes[itype].Data()) << std::endl;
    return;
  }
  // 注意：TObject::Write() 写的是 gDirectory。原来 histTriggers->Write() 在打开输出文件之前
  // 调用，gDirectory 还是只读的 fFileTrigger，所以那个对象谁也没写进去。
  fFileNew->cd();
  hist1DTriggers->Write();
  if (histTriggers) // 二维 (pT x multiplicity) 触发粒子分布
    histTriggers->Write(Form("hTrigger_%s", multiplicityNames[multClass].Data()), TObject::kOverwrite);

  // TF1 *func_all = new TF1("func_all", "[7]+[4]*TMath::Exp(-0.5*((x+TMath::Pi())/[6])*((x+TMath::Pi())/[6]))+[1]*TMath::Exp(-0.5*((x-[2])/[3])*((x-[2])/[3])) + [4]*TMath::Exp(-0.5*((x-[5])/[6])*((x-[5])/[6]))+[1]*TMath::Exp(-0.5*((x+2*TMath::Pi())/[3])*((x+2*TMath::Pi())/[3]))", -1. / 2. * TMath::Pi(), +3. / 2. * TMath::Pi());
  TF1 *func_all = new TF1("func_all", SignalAndFlowFunc, -1. / 2. * TMath::Pi() + 1e-5, +3. / 2. * TMath::Pi() - 1e-5, 7);
  TCanvas *c2 = new TCanvas("c2", "c2", 9000, 4000);
  c2->Divide(3, 2);
  int nfile = closuretest ? 1 : 3;

  for (Int_t iPt = ptassonbin[0]; iPt < ptassonbin[1]; iPt++) {
    TCanvas *c1 = Plotter::CreateCanvas("c1");
    for (Int_t iFile = 0; iFile < nfile; iFile++) { // side-band subtraction
      if (!fFile[iFile] || fFile[iFile]->IsZombie()) {
        std::cerr << "[CalculateYieldFit] fFile[" << iFile << "] 打不开，跳过 iPt=" << iPt << std::endl;
        fHistCorrected[iPt][0] = nullptr;
        break;
      }
      fHistCorrected[iPt][iFile] = (TH2D *)fFile[iFile]->Get(Form("fHistCorrected_%s_pt%d_ptTrigg%d",
                                                                  name[particleType].Data(), iPt, ptTriggBin));
      if (!fHistCorrected[iPt][iFile]) {
        std::cerr << "[CalculateYieldFit] 文件里没有 fHistCorrected_" << name[particleType].Data()
                  << "_pt" << iPt << "_ptTrigg" << ptTriggBin << "（iFile=" << iFile << "）" << std::endl;
        fHistCorrected[iPt][0] = nullptr;
        break;
      }
      if (part > 0 && part < 4)
        fHistCorrected[iPt][iFile]->Add((TH2F *)fFile2[iFile]->Get(Form("fHistCorrected_%s_pt%d_ptTrigg%d",
                                                                        name[particleType + 1].Data(), iPt, ptTriggBin)));
      std::cout << "处理文件: " << iFile << ";" << iPt << std::endl;
      if (iFile > 0)
        fHistCorrected[iPt][0]->Add(fHistCorrected[iPt][iFile], -1);
    }
    if (iPt > 0 && iPt < 6) {

      c2->cd(iPt);
      // 下面是画mixevent的图
      fHistCorrected[iPt][0]->GetZaxis()->SetMaxDigits(2);
      fHistCorrected[iPt][0]->SetTitle(Form("h-%s Signal-SideBand Cent %s,%g < p_{T}^{trigg} < %g GeV/#font[12]{c}, %g < p_{T}^{assoc} < %g GeV/#font[12]{c}", finalNames[part].Data(), multiplicityPave[multClass].Data(),
                                            axisPtTrig->GetBinLowEdge(ptTriggBin), axisPtTrig->GetBinUpEdge(ptTriggBin), axisPtasso->GetBinLowEdge(iPt), axisPtasso->GetBinUpEdge(iPt)));
      fHistCorrected[iPt][0]->DrawCopy("surf2");
      fHistCorrected[iPt][0]->DrawCopy("surf same");
    }
    c1->cd();
    fHistCorrected[iPt][0]->Write();
    fHistCorrected[iPt][0]->GetXaxis()->SetRangeUser(-etaRange, etaRange);

    if (!fHistCorrected[iPt][0]) {
      std::cerr << "[CalculateYieldFit] fHistCorrected[" << iPt << "][0] 为空，跳过这个 pT bin" << std::endl;
      continue;
    }
    fHistCorrectedProjection[iPt] = (TH1F *)fHistCorrected[iPt][0]->ProjectionY();
    if (!fHistCorrectedProjection[iPt]) {
      std::cerr << "[CalculateYieldFit] ProjectionY() 返回空（Δη 范围内可能没有 bin），跳过 iPt=" << iPt << std::endl;
      continue;
    }
    float rebins = 1;
    if (rebins != 1)
      fHistCorrectedProjection[iPt]->RebinX(rebins);
    TH1F *fHistCorrectedProjectionClone = (TH1F *)fHistCorrectedProjection[iPt]->Clone();
    float guiyi = fHistCorrected[iPt][0]->GetYaxis()->GetBinWidth(2) * rebins;
    for (int i = 1; i <= fHistCorrectedProjectionClone->GetNbinsX(); i++) {
      fHistCorrectedProjectionClone->SetBinContent(i, nTrigg);
      // fHistCorrectedProjectionClone->SetBinError(i, nTriggErr);
    }
    fHistCorrectedProjectionClone->Scale(guiyi);
    fHistCorrectedProjection[iPt]->Divide(fHistCorrectedProjectionClone);
    std::cout << "归一化因子：" << nTrigg << std::endl;

    TH1F *fHistCorrectedProjectionclone = (TH1F *)fHistCorrectedProjection[iPt]->Clone();
    fHistCorrectedProjectionclone->GetXaxis()->SetRangeUser(TMath::Pi(), 1.5 * TMath::Pi());
    float top = fHistCorrectedProjection[iPt]->GetMaximum();
    float bottom = fHistCorrectedProjection[iPt]->GetMinimum();
    float high = top - bottom;
    float awayh = fHistCorrectedProjection[iPt]->GetBinContent(fHistCorrectedProjection[iPt]->FindBin(3.1415)) - bottom;
    float ptMid = fHistNear->GetBinCenter(iPt - ptassonbin[0] + 1);
    float par0 = 0, par1 = 0., par2 = 0.;
    float par0err = 0, par1err = 0., par2err = 0.;
    double zyamBase = 0., zyamBaseErr = 0.; // 供下面的误差带使用
    // par = v_assoc(pT) * <v_trig>：两项独立，按 |B|σ_A ⊕ |A|σ_B 传播
    const double v2Assoc = sfv2Pair.first->Eval(ptMid);
    const double v2AssocErr = sfv2Pair.second ? sfv2Pair.second->Interpolate(ptMid) : 0.;
    const double v3Assoc = sfv3Pair.first->Eval(ptMid);
    const double v3AssocErr = sfv3Pair.second ? sfv3Pair.second->Interpolate(ptMid) : 0.;
    par1 = v2Assoc * triggerV2;
    par2 = v3Assoc * triggerV3;
    par1err = std::sqrt(std::pow(v2AssocErr * triggerV2, 2) + std::pow(v2Assoc * triggerV2Error, 2));
    par2err = std::sqrt(std::pow(v3AssocErr * triggerV3, 2) + std::pow(v3Assoc * triggerV3Error, 2));
    std::cout << "[flow] par1=" << par1 << " +/- " << par1err << " (assoc v2=" << v2Assoc << " +/- "
              << v2AssocErr << ", trig <v2>=" << triggerV2 << " +/- " << triggerV2Error << ")" << std::endl
              << "[flow] par2=" << par2 << " +/- " << par2err << " (assoc v3=" << v3Assoc << " +/- "
              << v3AssocErr << ", trig <v3>=" << triggerV3 << " +/- " << triggerV3Error << ")" << std::endl;
    // fHistCorrectedProjection[iPt]->GetYaxis()->SetRangeUser(5, 12);
    func_all->SetParameter(3, high);
    func_all->SetParameter(4, 0.4);
    func_all->SetParameter(5, 0.5 * awayh);
    func_all->SetParameter(6, 0.4);
    // func_all->SetParLimits(0, 0.9 * bottom, bottom + high / 2);
    func_all->SetParLimits(3, 0, high); // nearside
    func_all->SetParLimits(4, 0.1, 0.4);
    func_all->SetParLimits(5, 0.2 * awayh, awayh);
    func_all->SetParLimits(6, 0.1, 0.4);
    // func_all->FixParameter(0,fHistCorrectedProjection[iPt]->GetBinContent(fHistCorrectedProjection[iPt]->GetMinimumBin()));
    func_all->FixParameter(1, par1);
    func_all->FixParameter(2, par2);

    // ---- 确定基线 [0]：ZYAM ----
    if (useZYAM) {
      const std::pair<double, double> zyam = GetZYAMFromDeltaPhi(fHistCorrectedProjection[iPt], 0.8, 2.0, par1, par2);
      func_all->FixParameter(0, zyam.first);
      func_all->SetParError(0, zyam.second);
      zyamBase = zyam.first;
      zyamBaseErr = zyam.second;
      std::cout << "[ZYAM] 使用 [0] = " << zyam.first << " +/- " << zyam.second << std::endl;
    } else {
      func_all->SetParameter(0, 0.9 * bottom);
    }
    if (!fHistCorrectedProjection[iPt]) {
      std::cerr << "[CalculateYieldFit] fHistCorrectedProjection[" << iPt << "] 为空，跳过拟合" << std::endl;
      continue;
    }
    TFitResultPtr fitresult = fHistCorrectedProjection[iPt]->Fit("func_all", "ns");
    Plotter::SetHist(fHistCorrectedProjection[iPt], "", 20, kBlack, 1.3, 0, 1, 2);
    Plotter::SetHistAxes(fHistCorrectedProjection[iPt], "#Delta#varphi", "#frac{1}{N_{trigg}} #frac{dN}{d#Delta#varphi}");

    fHistCorrectedProjection[iPt]->Draw();
    TH1D *etaGapProj = nullptr;
    TF1 *flowbyetagap = GetFlowBaselineFromEtaGap(fHistCorrected[iPt][0], Form("flowEtaGap_pt%d", iPt), etaGapLow, etaGapHigh, etaRange, par1, par2, nTrigg, &etaGapProj);
    if (etaGapProj) {
      Plotter::SetHist(etaGapProj, "", 24, kBlue, 0.70, 0, 2, 1);
      etaGapProj->Draw("same");
    }

    // ---- 图例：标出两条曲线各自的 Δη 范围 ----

    TLegend *legProj = Plotter::CreateLegend(0.25, 0.67, 0.88, 0.98, 0.036);
    legProj->SetBorderSize(1);
    legProj->SetFillStyle(1001);
    legProj->AddEntry(fHistCorrectedProjection[iPt],
                      Form("|#Delta#eta| < %.1f", (double)etaRange), "pl");
    legProj->AddEntry(etaGapProj, Form("%.1f < |#Delta#eta| < %.1f, Scaled(%.1f)", etaGapLow, etaGapHigh, etaRange / (etaGapHigh - etaGapLow)), "pl");
    legProj->Draw("same");

    TF1 *flow23 = new TF1(Form("flow23_pt%d", iPt), flowFunc, -TMath::Pi() / 2, 3 * TMath::Pi() / 2, 3);
    std::cout << "ptMid: " << ptMid << " s2: " << sfv2Pair.first->Eval(ptMid) << " s3: " << sfv3Pair.first->Eval(ptMid) << " hfv2: " << triggerV2 << " hfv3: " << triggerV3 << std::endl;

    par0 = func_all->GetParameter(0);
    par0err = func_all->GetParError(0);
    flow23->SetParameter(0, par0);
    flow23->SetParameter(1, par1);
    flow23->SetParameter(2, par2);
    // 参数误差（zyam 只在上面那个 if 块里可见，块外要用存下来的 zyamBaseErr）
    flow23->SetParError(0, useZYAM ? zyamBaseErr : par0err);
    flow23->SetParError(1, par1err); // 不是 par1：这里要的是不确定度
    flow23->SetParError(2, par2err);
    TF1 *flowfinal = flow23;
    flowfinal->SetLineColor(kRed);
    if (!isPPRef) {
      // ---- 流函数误差带（见 MakeFlowErrorBand）----
      TGraph *flowBand = MakeFlowErrorBand(flowfinal, flowfinal->GetParError(0), par1err, par2err, 120, kRed, 0.20);
      if (flowBand)
        flowBand->Draw("F same");
      flowfinal->Draw("same");
    }
    double xminnear = -nearwidth;
    double xmaxnear = nearwidth;
    double xminaway = TMath::Pi() - awaywidth;
    double xmaxaway = TMath::Pi() + awaywidth;

    double integralnear = flowfinal->Integral(xminnear, xmaxnear);
    double integralaway = flowfinal->Integral(xminaway, xmaxaway);

    Double_t chi2 = fitresult->Chi2() / func_all->GetNDF();
    TPaveText *pave = new TPaveText();
    Plotter::SetPaveText(pave, 42, 0.036, 0, 0, 33, 0, 0.55, 0.97, 0.65, 0.95);

    // pave->AddText("ALICE, Work in Progress");
    if (isPPRef) {
      pave->AddText("PPref, 5.36 TeV");
    } else {
      pave->AddText("PbPb, 5.36 TeV");
    }
    pave->AddText(Form("%s", multiplicityPave[multClass].Data()));
    pave->AddText(Form("h-%s", finalNames[part].Data()));
    pave->AddText(Form("%g < #font[12]{p}^{trigg}_{T} < %g GeV/#font[12]{c}", axisPtTrig->GetBinLowEdge(ptTriggBin), axisPtTrig->GetBinUpEdge(ptTriggBin)));
    pave->AddText(Form("%g < #font[12]{p}^{assoc}_{T} < %g GeV/#font[12]{c}", axisPtasso->GetBinLowEdge(iPt), axisPtasso->GetBinUpEdge(iPt)));
    // pave->AddText(Form("#chi^{2}/NDF=%f", chi2));
    pave->Draw("same");

    fHistCorrectedProjection[iPt]->SetName(Form("phiProj_withBckg_pT%d", iPt));
    fHistCorrectedProjection[iPt]->Write();
    bool substractFlow = 1;
    bool caculateyieldbyfit = 0;
    fHistBckg[iPt] = (TH1F *)fHistCorrectedProjection[iPt]->Clone(Form("fHistBckg_pt%d", iPt));
    for (int i = 1; i <= fHistBckg[iPt]->GetNbinsX(); i++) {
      double content = 0;
      double error = par0err;
      if (substractFlow) {
        const double x = fHistBckg[iPt]->GetBinCenter(i);
        content = flowfinal->Eval(x);
        const double base = flowfinal->GetParameter(0);
        const double cos2x = TMath::Cos(2. * x);
        const double cos3x = TMath::Cos(3. * x);
        const double shape = 1. + 2. * flowfinal->GetParameter(1) * cos2x + 2. * flowfinal->GetParameter(2) * cos3x;
        // Propagate independent parameter errors at the bin center, as in MakeFlowErrorBand.
        error = std::sqrt(std::pow(shape * flowfinal->GetParError(0), 2) +
                          std::pow(2. * base * cos2x * flowfinal->GetParError(1), 2) +
                          std::pow(2. * base * cos3x * flowfinal->GetParError(2), 2));
      } else {
        content = par0;
      }
      fHistBckg[iPt]->SetBinContent(i, content);
      fHistBckg[iPt]->SetBinError(i, error);
    }
    fHistBckg[iPt]->SetName(Form("underlying_ev_pT%d", iPt));
    fHistBckg[iPt]->Write();
    if (bckg == 0 && !caculateyieldbyfit) {
      yield_UE[iPt] = fHistBckg[iPt]->IntegralAndError(fHistBckg[iPt]->GetXaxis()->GetFirst(), fHistBckg[iPt]->GetXaxis()->GetLast(), yield_UE_error[iPt], "width");
    }
    c1->SaveAs(Form("../analysisresult/%s/Plots/Fits/%s/DeltaPhiFitNoBg%s_ptass%i_%s_ptTrigg_%g.png",
                    resultfolder.Data(), nameSave[part].Data(),
                    ct.c_str(), iPt, multiplicityNames[multClass].Data(), ptTriggBins[0]));
    delete c1;

    if (isPPRef) {
      substractFlow = 0;
      std::cout << "ppref不进行flow减法" << std::endl;
    }
    if (!caculateyieldbyfit) {
      fHistCorrectedProjection[iPt]->Add(fHistBckg[iPt], -1);
      fHistCorrectedProjection[iPt]->SetName(Form("phiProj_noBckg_pT%d", iPt));
      fHistCorrectedProjection[iPt]->Write();
    }

    if (caculateyieldbyfit) {
      yields[0][iPt] = func_all->Integral(xminnear, xmaxnear);
      yields[1][iPt] = func_all->Integral(xminaway, xmaxaway);
      yields_err[0][iPt] = func_all->IntegralError(xminnear, xmaxnear, fitresult->GetParams(), fitresult->GetCovarianceMatrix().GetMatrixArray(), 0.001);
      yields_err[1][iPt] = func_all->IntegralError(xminaway, xmaxaway, fitresult->GetParams(), fitresult->GetCovarianceMatrix().GetMatrixArray(), 0.001);
      fHistCorrectedProjection[iPt]->Add(fHistBckg[iPt], -1);
      fHistCorrectedProjection[iPt]->SetName(Form("phiProj_noBckg_pT%d", iPt));
      fHistCorrectedProjection[iPt]->Write();
    } else {
      yields[0][iPt] = fHistCorrectedProjection[iPt]->IntegralAndError(fHistCorrectedProjection[iPt]->FindBin(xminnear), fHistCorrectedProjection[iPt]->FindBin(xmaxnear), yields_err[0][iPt], "width");
      yields[1][iPt] = fHistCorrectedProjection[iPt]->IntegralAndError(fHistCorrectedProjection[iPt]->FindBin(xminaway), fHistCorrectedProjection[iPt]->FindBin(xmaxaway), yields_err[1][iPt], "width");
    }
    if (substractFlow && caculateyieldbyfit) {
      yields[0][iPt] -= integralnear;
      yields[1][iPt] -= integralaway;
    }
    if (isPPRef && caculateyieldbyfit) {
      yields[0][iPt] -= par0 * (xmaxnear - xminnear);
      yields[1][iPt] -= par0 * (xmaxaway - xminaway);
    }
    fHistAway->SetBinContent(iPt, scaleFactor * yields[1][iPt] / (fHistAway->GetXaxis()->GetBinWidth(iPt)));
    fHistAway->SetBinError(iPt, scaleFactor * yields_err[1][iPt] / (fHistAway->GetXaxis()->GetBinWidth(iPt)));
    fHistNear->SetBinContent(iPt, scaleFactor * yields[0][iPt] / (fHistNear->GetXaxis()->GetBinWidth(iPt)));
    fHistNear->SetBinError(iPt, scaleFactor * yields_err[0][iPt] / (fHistNear->GetXaxis()->GetBinWidth(iPt)));
    fHistUE->SetBinContent(iPt, scaleFactor * yield_UE[iPt] / (fHistUE->GetXaxis()->GetBinWidth(iPt)));
    fHistUE->SetBinError(iPt, scaleFactor * yield_UE_error[iPt] / (fHistUE->GetXaxis()->GetBinWidth(iPt)));
  }
  c2->SaveAs(Form("../analysisresult/%s/Plots/%s2D/S-B/S-B%s_%s_ptTrigg_%g.png",
                  resultfolder.Data(), name[part].Data(), ct.c_str(), multiplicityNames[multClass].Data(), ptTriggBins[ptTriggBin]));
  delete c2;
  Plotter::SetHistAxes(fHistNear, "#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})", "1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
  Plotter::SetHist(fHistNear, "", 20, kRed + 1, 1.);

  Plotter::SetHistAxes(fHistAway, "#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})", "1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
  Plotter::SetHist(fHistAway, "", 20, kBlue + 1, 1.);

  Plotter::SetHistAxes(fHistUE, "#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})", "1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
  Plotter::SetHist(fHistUE, "", 20, kGreen + 1, 1.);

  TCanvas *can = Plotter::CreateCanvas("c");
  // TCanvas *can = new TCanvas("c", "", 800, 1000);
  // can->Divide(1, 2);
  // TPad *pad1 = new TPad("pad1", "Upper Pad", 0, 0.3, 1, 1);
  // TPad *pad2 = new TPad("pad2", "Lower Pad", 0, 0, 1, 0.3);
  // pad1->SetMargin(0.12, 0.05, 0, 0.1);
  // pad2->SetMargin(0.12, 0.05, 0.3, 0.);
  // pad1->SetFrameBorderMode(0);
  // pad2->SetFrameBorderMode(0);
  // pad1->Draw();
  // pad2->Draw();
  // pad1->cd();
  // gStyle->SetErrorX(0.01);
  // can->GetPadSave()->SetLogy();

  // fHistNear->GetYaxis()->SetRangeUser(0.00000001, 1.5 * fHistNear->GetMaximum());
  // cout<<fHistUE->GetMinimum()<<"  "<<fHistNear->GetMaximum()<<endl;
  float maxY = TMath::Max(fHistNear->GetBinContent(ptassonbin[0]), fHistAway->GetBinContent(ptassonbin[0]));
  float minY = TMath::Min(fHistNear->GetBinContent(ptassonbin[1]), fHistAway->GetBinContent(ptassonbin[1]));

  TH1D *iHistNear = (TH1D *)fHistNear->Clone();
  TH1D *iHistAway = (TH1D *)fHistAway->Clone();
  iHistAway->Divide(fHistNear);
  float minx = part == 0 ? 1 : 2;
  iHistAway->GetXaxis()->SetRangeUser(minx, 8);
  fHistAway->GetXaxis()->SetRangeUser(minx, 8);
  fHistNear->GetXaxis()->SetRangeUser(minx, 8);
  float scaleue = 0.9 * fHistAway->GetBinContent(fHistAway->FindBin(minx + 0.1)) / fHistUE->GetBinContent(fHistUE->FindBin(minx + 0.1));
  fHistUE->Scale(scaleue);
  fHistUE->GetXaxis()->SetLimits(minx - 0.2, 8.2);
  fHistUE->GetXaxis()->SetRangeUser(minx, 8);
  double globalMax = std::max({fHistAway->GetBinContent(fHistNear->GetMaximumBin()), fHistNear->GetBinContent(fHistNear->GetMaximumBin()), fHistUE->GetBinContent(fHistUE->GetMaximumBin())});
  cout << "globalMax: " << globalMax << endl;
  fHistNear->GetYaxis()->SetRangeUser(0, 1.2 * globalMax);
  fHistNear->DrawCopy("");
  fHistAway->DrawCopy("p same");
  fHistUE->Draw("p same");
  TCanvas *cue = new TCanvas("c3", "", 800, 500);
  fHistUE->Draw("");
  cue->SaveAs(Form("../analysisresult/%s/Plots/Yields/%s/%s/Corrected/YieldUEFit_%s_%s_fullrangePeak_11_%s_ptTrigg%d.png",
                   resultfolder.Data(), nameSave[part].Data(), variationTypes[itype].Data(),
                   nameSave[part].Data(), multiplicityNames[multClass].Data(), nameBackground[bckg].Data(), ptTriggBin));
  delete cue;
  // 关键：新建 cue 时 gPad 变成了 cue，delete 之后 gPad 不再指向 can 的 pad，
  // 后面 pave/legend 的 Draw("same") 就画到"空气"里了 —— 这里必须切回 can。
  can->cd();

  // can->SetLogy();
  fHistNear->Write();
  iHistAway->SetName(Form("iHistAway_%s_%s_ptTrigg%d", name[particleType].Data(), multiplicityNames[multClass].Data(), ptTriggBin));
  iHistAway->Write();
  std::cout << "fHistNear written" << std::endl;
  fHistAway->Write();
  fHistUE->Write();

  TPaveText *pave = new TPaveText();
  Plotter::SetPaveText(pave, 42, 0.05, 0, 0, 33, 0, 0.55, 0.95, 0.65, 0.95);
  // pave->AddText("ALICE, Work in Progress");
  if (isPPRef) {
    pave->AddText("PPref, 5.36 TeV");
  } else {
    pave->AddText("PbPb, 5.36 TeV");
  }
  pave->AddText(Form("%s", multiplicityPave[multClass].Data()));
  pave->AddText(Form("h-%s", finalNames[part].Data()));
  pave->AddText(Form("%g < #font[52]{p}^{trigg}_{T} < %g GeV/#font[52]{c}", axisPtTrig->GetBinLowEdge(ptTriggBin), axisPtTrig->GetBinUpEdge(ptTriggBin)));
  pave->AddText(Form("|#Delta#eta| < %.1f", etaRange));
  pave->Draw("same");

  // 把 pave 存进 Yields 文件，供 Calculateclosuretest.c 读取 |#Delta#eta|
  // （原来这里只 Draw 到画布、只存了 PNG，ROOT 文件里没有 TPaveText，
  //   所以 Calculateclosuretest.c 读 etaRange 会读不到）
  fFileNew->cd();
  pave->Write("paveEtaRange", TObject::kOverwrite);
  TLegend *leg = Plotter::CreateLegend(0.55, 0.8, 0.35, 0.6, 0.05);
  leg->AddEntry(fHistNear, Form("Near-side, |#Delta#varphi|<%.1f", nearwidth), "pl");
  leg->AddEntry(fHistAway, Form("Away-side, |#Delta#varphi-#pi|<%.1f", awaywidth), "pl");
  leg->AddEntry(fHistUE, Form("UE #times 1/%.4g", 1. / scaleue), "pl");
  leg->Draw("same");
  // pad2->cd(); // 选中下Pad

  // TH1F *fRatio = (TH1F *)fHistNear->Clone("fRatio"); // 克隆fHistNear作为比值容器
  // fRatio->Divide(fHistAway);                         // 计算 fHistNear / fHistAway

  // fRatio->GetYaxis()->SetLabelSize(0.1); // 刻度数字字体大小（占Pad高度的比例）
  // fRatio->GetYaxis()->SetTitleSize(0.6); // 轴标题字体大小
  // fRatio->GetYaxis()->SetTitleFont(42);   // 标题字体（42为ROOT默认黑体）
  // fRatio->GetYaxis()->SetLabelFont(42);   // 刻度数字字体

  // Plotter::SetHistAxes(fRatio, "#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})", "Near / Away");
  // fRatio->SetMarkerStyle(20);
  // fRatio->SetMarkerColor(kBlack);
  // fRatio->SetLineColor(kBlack);
  // fRatio->GetYaxis()->SetRangeUser(0, 2); // 根据数据调整Y范围，这里设为0-2
  // fRatio->Draw("ep"); // "ep"：带误差棒的点
  can->SaveAs(Form("../analysisresult/%s/Plots/Yields/%s/%s/Corrected/YieldFit%s_%s_%s_fullrangePeak_11_%s_ptTrigg%d.png",
                   resultfolder.Data(), nameSave[part].Data(), variationTypes[itype].Data(),
                   ct.c_str(), nameSave[part].Data(), multiplicityNames[multClass].Data(), nameBackground[bckg].Data(), ptTriggBin));

  fFileNew->Close();
}

TF1 *GetFlowBaselineFromEtaGap(TH2D *h2d, const char *funcName, double etaLo, double etaHi,
                               Double_t etaRange, float v2, float v3, Float_t nTrigg,
                               TH1D **projOut) {
  TH2 *hPos = (TH2 *)h2d->Clone(Form("%s_pos", funcName));
  hPos->GetXaxis()->SetRangeUser(etaLo, etaHi);
  TH1D *projPos = hPos->ProjectionY(Form("%s_projPos", funcName));

  // 2) 负 Δη 区间：[-etaHi, -etaLo] → 投影到 Δφ
  TH2 *hNeg = (TH2 *)h2d->Clone(Form("%s_neg", funcName));
  hNeg->GetXaxis()->SetRangeUser(-etaHi, -etaLo);
  TH1D *projNeg = hNeg->ProjectionY(Form("%s_projNeg", funcName));

  // 3) 两个区间相加（误差按平方和自动传递）
  projPos->Add(projNeg);
  projPos->GetXaxis()->SetTitle("#Delta#varphi");
  projPos->GetYaxis()->SetTitle("d#font[52]{N}/d#Delta#varphi");

  // 4) 归一化：与 fHistCorrectedProjection（= ProjectionY / nTrigg / binWidth）同尺度
  const double widthPos = hPos->GetXaxis()->GetBinUpEdge(hPos->GetXaxis()->GetLast()) -
                          hPos->GetXaxis()->GetBinLowEdge(hPos->GetXaxis()->GetFirst());
  const double widthNeg = hNeg->GetXaxis()->GetBinUpEdge(hNeg->GetXaxis()->GetLast()) -
                          hNeg->GetXaxis()->GetBinLowEdge(hNeg->GetXaxis()->GetFirst());
  const double etaWidth = widthPos + widthNeg;
  projPos->Scale(2 * etaRange / etaWidth / nTrigg / projPos->GetXaxis()->GetBinWidth(2));

  // 5) 空投影检查 —— 必须在把 projPos 交给调用方之前做，否则后面会用到已释放的内存
  if (projPos->Integral() <= 0.) {
    std::cerr << "[GetFlowBaselineFromEtaGap] |#Delta#eta| in [" << etaLo << "," << etaHi
              << "] 区域内投影积分为 " << projPos->Integral() << "，无法拟合" << std::endl;
    delete projPos;
    delete projNeg;
    delete hPos;
    delete hNeg;
    return nullptr;
  }

  // 6) 交给调用方（不再 delete），或由本函数负责释放
  if (projOut) {
    projPos->SetDirectory(nullptr); // 脱离 gDirectory，防止被文件带走
    *projOut = projPos;
  } else {
    delete projPos;
  }

  // 7) 找最小值/最大值给拟合初值
  double yMin = 1e30, yMax = -1e30;
  for (int iY = 1; iY <= projPos->GetNbinsX(); ++iY) {
    const double v = projPos->GetBinContent(iY);
    if (v < yMin)
      yMin = v;
    if (v > yMax)
      yMax = v;
  }

  // 8) 拟合：函数定义域覆盖整个 Δφ 轴，但只拟合 [-π/2, π/2]
  // 参数编号必须连续从 [0] 开始：TFormula 按公式里出现的 [i] 建立参数表，
  // 直接写 "[1]*(...)" 会让 p0 不存在，SetParNames 和 Fit 都会失败。
  // 用 [0]*(1+2[1]cos2x+2[2]cos3x)：[0]=基线, [1]=v2, [2]=v3（与 flow23 同一形式，无简并）。
  TF1 *flowFit = new TF1(funcName, "[0]*(1+2*[1]*TMath::Cos(2*x)+2*[2]*TMath::Cos(3*x))",
                         -TMath::Pi() / 2, 3 * TMath::Pi() / 2);
  flowFit->SetParNames("base", "v2", "v3");
  flowFit->SetParameter(0, (yMin > 0.) ? yMin : 0.);
  flowFit->SetParLimits(0, 0., yMax);
  flowFit->FixParameter(1, v2);
  flowFit->FixParameter(2, v3);

  TFitResultPtr fitres = projPos->Fit(funcName, "QSn", "", -TMath::Pi() / 2, TMath::Pi() / 2);
  if (!fitres.Get() || (int)fitres != 0) {
    std::cerr << "[GetFlowBaselineFromEtaGap] 拟合失败（status=" << (int)fitres << "）" << std::endl;
    delete projNeg;
    delete hPos;
    delete hNeg;
    delete flowFit;
    return nullptr;
  }

  std::cout << "[GetFlowBaselineFromEtaGap] |#Delta#eta| in [" << etaLo << "," << etaHi
            << "], etaWidth=" << etaWidth << " -> base=" << flowFit->GetParameter(0)
            << ", v2=" << flowFit->GetParameter(1)
            << ", v3=" << flowFit->GetParameter(2) << std::endl;

  delete projNeg;
  delete hPos;
  delete hNeg;
  return flowFit;
}

//____________________________________________________________________
// 用已经按中心度切好的 trigger 谱，对 v(pT) 做加权平均，并给出加权平均的误差：
//     <v>    = Σ w(pT)*v(pT) / Σ w(pT)
//     σ(<v>) = sqrt( Σ (w(pT)*σ(pT))^2 ) / Σ w(pT)
// 其中 w = histTriggers 在该 pT bin 的内容，v = gPair.first->Eval(pT)，σ = gPair.second 在该 pT 的值。
std::pair<double, double> GetTriggerWeightedFlow(TH1 *histTriggers,
                                                 const std::pair<TGraphAsymmErrors *, TH1F *> &gPair,
                                                 double ptLo, double ptHi, bool takeAverage) {
  if (takeAverage) {
    TAxis *axPt = histTriggers->GetXaxis();
    double sumW = 0., sumWV = 0., sumW2sig2 = 0.;
    int nUsed = 0;
    for (int ib = axPt->FindBin(ptLo); ib <= axPt->GetNbins(); ++ib) {
      if (axPt->GetBinLowEdge(ib) >= ptHi)
        break; // 只统计 pT < ptHi 的 bin

      const double w = histTriggers->GetBinContent(ib);
      const double x = axPt->GetBinCenter(ib);
      const double v = gPair.first->Eval(x);
      const double sig = gPair.second ? gPair.second->Interpolate(x) : 0.; // TH1 自带线性插值

      sumW += w;
      sumWV += w * v;
      sumW2sig2 += (w * sig) * (w * sig); // 独立误差传播
      ++nUsed;
    }

    if (sumW <= 0.) {
      std::cerr << "[GetTriggerWeightedFlow] pT∈[" << ptLo << "," << ptHi
                << "] 内没有有效的 trigger 权重" << std::endl;
      return {0., 0.};
    }

    const double mean = sumWV / sumW;
    const double meanErr = std::sqrt(sumW2sig2) / sumW;
    std::cout << "[GetTriggerWeightedFlow] 用 " << nUsed << " 个 pT bin（" << ptLo << "–" << ptHi
              << " GeV/c）加权 -> <v> = " << mean << " +/- " << meanErr << std::endl;
    return {mean, meanErr};
  } else {
    double bincenter = 0.5 * (ptLo + ptHi);
    const double mean = gPair.first->Eval(bincenter);
    const double meanErr = gPair.second->Interpolate(bincenter);
    std::cout << "[GetTriggerWeightedFlow] 不加权，直接取 pT=" << bincenter
              << " GeV/c -> v = " << mean << " +/- " << meanErr << std::endl;
    return {mean, meanErr};
  }
}
std::pair<double, double> GetZYAMFromDeltaPhi(TH1F *h, double xlo, double xhi, double v2, double v3) {
  if (!h) {
    std::cerr << "[GetZYAMFromDeltaPhi] 输入直方图为空" << std::endl;
    return {0., 0.};
  }

  const int nB = h->GetNbinsX();
  int iLo = h->FindBin(xlo);
  int iHi = h->FindBin(xhi);
  if (iLo < 1)
    iLo = 1;
  if (iHi > nB)
    iHi = nB;
  if (iLo > iHi) {
    std::cerr << "[GetZYAMFromDeltaPhi] 区间 [" << xlo << ", " << xhi << "] 不在直方图范围内" << std::endl;
    return {0., 0.};
  }

  // 1) 区间内找最小 bin
  int iMin = iLo;
  double vMin = h->GetBinContent(iLo);
  for (int ib = iLo + 1; ib <= iHi; ++ib) {
    const double v = h->GetBinContent(ib);
    if (v < vMin) {
      vMin = v;
      iMin = ib;
    }
  }

  // 2) 最小值 bin + 左右各一个 bin，共 3 个 bin 的误差加权平均
  double sumW = 0., sumWV = 0.;
  int nUsed = 0;
  int nearbins = 0;
  for (int ib = iMin - nearbins; ib <= iMin + nearbins; ++ib) {
    const double c = h->GetBinContent(ib);
    const double e = h->GetBinError(ib);
    const double w = 1. / (e * e);
    sumW += w;
    sumWV += w * c;
    ++nUsed;
  }
  const double avg = sumWV / sumW;
  const double avgErr = std::sqrt(1. / sumW);

  // 3) 除以该处的流调制形状
  const double xRef = h->GetBinCenter(iMin);
  const double flowShape = 1. + 2. * v2 * TMath::Cos(2. * xRef) + 2. * v3 * TMath::Cos(3. * xRef);

  const double zyam0 = avg / flowShape;
  const double zyam0Err = avgErr / flowShape;
  std::cout << "[GetZYAMFromDeltaPhi] x_min=" << xRef << " (bin " << iMin << ", 平均 " << nUsed
            << " 个 bin), data=" << avg << " +/- " << avgErr
            << ", flowShape=" << flowShape << " -> [0]=" << zyam0 << " +/- " << zyam0Err << std::endl;
  return {zyam0, zyam0Err};
}
//____________________________________________________________________
// 画出流函数的误差带（返回 TGraph，调用方负责 Draw / delete）。
//   f(x) = b*(1 + 2 v2 cos2x + 2 v3 cos3x)，  b=[0], v2=[1], v3=[2]
//   σ_f² = (∂f/∂b·σ_b)² + (∂f/∂v2·σ_v2)² + (∂f/∂v3·σ_v3)²
// correlated = false：σ_f 按三个来源独立做平方和（默认）；
// correlated = true ：保守包络，|∂f/∂b|σ_b + |∂f/∂v2|σ_v2 + |∂f/∂v3|σ_v3。
// 返回闭合多边形 TGraph（上半边 y+σ、下半边 y−σ），可直接 Draw("F same")。
TGraph *MakeFlowErrorBand(TF1 *flow, double sigB, double sigV2, double sigV3,
                          int nPts, Color_t color, double alpha, bool correlated) {
  if (!flow) {
    std::cerr << "[MakeFlowErrorBand] 输入 TF1 为空" << std::endl;
    return nullptr;
  }
  if (nPts < 2)
    nPts = 2;

  const double b = flow->GetParameter(0);
  const double v2 = flow->GetParameter(1);
  const double v3 = flow->GetParameter(2);
  const double xLo = flow->GetXmin();
  const double xHi = flow->GetXmax();

  TGraph *band = new TGraph(2 * (nPts + 1));
  band->SetName(Form("%s_errorBand", flow->GetName()));
  for (int i = 0; i <= nPts; ++i) {
    const double x = xLo + (xHi - xLo) * i / nPts;
    const double shape = 1. + 2. * v2 * TMath::Cos(2. * x) + 2. * v3 * TMath::Cos(3. * x);
    const double y = b * shape;
    const double eB = std::abs(shape * sigB);
    const double eV2 = std::abs(2. * b * TMath::Cos(2. * x) * sigV2);
    const double eV3 = std::abs(2. * b * TMath::Cos(3. * x) * sigV3);
    // correlated=false：三个来源独立，按平方和（标准误差传播）
    // correlated=true ：保守包络，直接线性相加（参数强相关时的上界）
    const double sy = correlated ? (eB + eV2 + eV3)
                                 : std::sqrt(eB * eB + eV2 * eV2 + eV3 * eV3);
    band->SetPoint(i, x, y + sy);                      // 上半边
    band->SetPoint(2 * (nPts + 1) - 1 - i, x, y - sy); // 下半边（闭合多边形）
  }
  band->SetFillColorAlpha(color, alpha);
  band->SetLineWidth(0);
  return band;
}

void getflowhadron(TFile *fileflow, TFile *fileflowAtlas, int Vn, Int_t multclass, int particleType) {
  std::string vn = std::to_string(Vn);
  TString multiplicityPave[] = {"MB", "0-5%", "5-10%", "10-20%", "20-30%", "30-40%", "40-50%", "50-70%", "70-100%"};

  int table = 0;
  int tableatlas = 0;
  if (multclass == 0)
    multclass = 1;
  if (multclass == 1) {
    table = Vn == 2 ? 15 : 17;
  } else {
    table = Vn == 2 ? multclass * 10 + 3 : multclass * 10 + 5;
  }
  tableatlas = Vn == 2 ? multclass + 2 : multclass + 13;

  // ---- 取图：ALICE 必须有，ATLAS 可选 ----
  TGraphAsymmErrors *flowhadron = (TGraphAsymmErrors *)fileflow->Get(Form("Table %d/Graph1D_y1", table));
  if (!flowhadron) {
    std::cerr << "[getflowhadron] 没找到 ALICE Table " << table << "（centrality "
              << multiplicityPave[multclass].Data() << "，v" << Vn << "），跳过" << std::endl;
  }
  TGraphAsymmErrors *flowhadronatlas = nullptr;
  if (fileflowAtlas)
    flowhadronatlas = (TGraphAsymmErrors *)fileflowAtlas->Get(Form("Table %d/Graph1D_y1", tableatlas));
  if (!flowhadronatlas)
    std::cerr << "[getflowhadron] 没找到 ATLAS Table " << tableatlas << "，本图只画 ALICE" << std::endl;

  // ---- 两支曲线的样式：靠颜色 + 形状区分实验 ----
  // ALICE：实心圆、红色
  flowhadron->SetMarkerStyle(kFullCircle);
  flowhadron->SetMarkerSize(1.15);
  flowhadron->SetMarkerColor(kRed + 1);
  flowhadron->SetLineColor(kRed + 1);
  flowhadron->SetLineWidth(2);
  flowhadron->SetFillStyle(0);

  // ATLAS：空心方块、蓝色（不同能量、不同实验）
  if (flowhadronatlas) {
    flowhadronatlas->SetMarkerStyle(kOpenSquare);
    flowhadronatlas->SetMarkerSize(1.15);
    flowhadronatlas->SetMarkerColor(kAzure + 2);
    flowhadronatlas->SetLineColor(kAzure + 2);
    flowhadronatlas->SetLineWidth(2);
    flowhadronatlas->SetFillStyle(0);
  }

  // ---- 画布与 frame ----
  TCanvas *cFlow = new TCanvas(Form("cFlow_hadron_v%d_m%d", Vn, multclass), "Flow", 800, 600);
  cFlow->SetMargin(0.15, 0.05, 0.14, 0.08);
  cFlow->SetTickx(1);
  cFlow->SetTicky(1);

  // 以 ATLAS 那支（pT 覆盖更宽）建 frame，再统一设范围
  TGraphAsymmErrors *frameGraph = flowhadronatlas ? flowhadronatlas : flowhadron;
  const double ymax = std::max(flowhadron->GetMaximum(),
                               flowhadronatlas ? flowhadronatlas->GetMaximum() : 0.);
  frameGraph->GetXaxis()->SetTitle("#font[52]{p}_{T} (GeV/#font[52]{c})");
  frameGraph->GetYaxis()->SetTitle(Form("#font[52]{v}_{%i}", Vn));
  frameGraph->SetTitle(Form("Hadron #font[52]{v}_{%i} vs #font[52]{p}_{T}", Vn));
  frameGraph->GetXaxis()->SetTitleSize(0.048);
  frameGraph->GetYaxis()->SetTitleSize(0.048);
  frameGraph->GetXaxis()->SetLabelSize(0.042);
  frameGraph->GetYaxis()->SetLabelSize(0.042);
  frameGraph->GetXaxis()->SetTitleOffset(1.05);
  frameGraph->GetYaxis()->SetTitleOffset(1.30);
  frameGraph->GetXaxis()->SetRangeUser(0., 20.);

  frameGraph->Draw("AP");
  if (frameGraph == flowhadronatlas)
    flowhadron->Draw("P same");
  else if (flowhadronatlas)
    flowhadronatlas->Draw("P same");
  // flowfit->Draw("same");

  // ---- 图例 ----
  TLegend *leg = new TLegend(0.6, 0.7, 0.88, 0.9);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.04);
  leg->AddEntry(flowhadron, "ALICE |#eta|<0.8 |#Delta#eta|>1", "pl");
  leg->AddEntry(flowhadronatlas, "ATLAS |#eta|<2.5 |#Delta#eta|>2", "pl");
  leg->Draw("same");

  // ---- 中心度与拟合质量 ----
  TPaveText *tpave = new TPaveText();
  Plotter::SetPaveText(tpave, 42, 0.042, 0, 0, 33, 0, 0.7, 0.95, 0.55, 0.7);
  tpave->AddText("Pb-Pb (5.02 TeV)");
  tpave->AddText(Form("Centrality %s", multiplicityPave[multclass].Data()));
  tpave->Draw("same");

  cFlow->SaveAs(Form("/home/mima/下载/Macros/analysisresult/flow/hadron_flowFit_mult_%i_hadron_v%i.png",
                     multclass, Vn));
  delete cFlow;
}
std::pair<TGraphAsymmErrors *, TH1F *> getflowhist(TFile *fileflow, float pt, int Vn, Int_t multclass, int particleType) {
  particleType += 1;
  std::string vn = std::to_string(Vn);
  TGraphAsymmErrors *flow = 0;
  TH1F *flowerror = 0;
  TDirectory *rootDir = fileflow->GetDirectory("/");
  TList *keys = rootDir->GetListOfKeys();
  TIter next(keys);
  TKey *key;
  std::string particleslabel[] = {"Hadron", "K^{0}_{S}", "#Lambda"};
  std::string particles[] = {"Hadron", "K0S", "LAMBDA"};
  std::string mult[] = {"05", "05", "510", "1020", "2030", "3040", "4050"};
  TString multiplicityPave[] = {"0-5%", "0-5%", "5-10%", "10-20%", "20-30%", "30-40%", "40-50%", "50-70%", "70-100%"};
  if (particleType < 0 || particleType > 2) {
    std::cerr << "[getflowhist] particleType=" << particleType << " 超出数组范围（0=Hadron,1=K0S,2=LAMBDA）" << std::endl;
    return std::make_pair<TGraphAsymmErrors *, TH1F *>(nullptr, nullptr);
  }
  std::string yAxisLabel = particles[particleType] + "_v" + vn + "_" + mult[multclass];
  if (particleType == 0) {
    int tableatlas = 0;
    tableatlas = Vn == 2 ? multclass + 2 : multclass + 13;
    flow = (TGraphAsymmErrors *)fileflow->Get(Form("Table %d/Graph1D_y1", tableatlas));
    flowerror = (TH1F *)fileflow->Get(Form("Table %d/Hist1D_y1_e2", tableatlas));
  } else {
    while ((key = (TKey *)next())) {
      TString dirName = key->GetName();
      TGraphAsymmErrors *flowt = (TGraphAsymmErrors *)fileflow->Get(Form("%s/Graph1D_y1", dirName.Data()));
      if (!flowt) // 目录里没有 Graph1D_y1 时跳过，别再解引用空指针
        continue;
      TString yTitle = flowt->GetYaxis()->GetTitle();

      if (yTitle.Contains(yAxisLabel.c_str())) {
        flow = flowt;
        flowerror = (TH1F *)fileflow->Get(Form("%s/Hist1D_y1_e2", dirName.Data()));
        std::cout << "  Found matching graph with y-title: " << yTitle.Data() << std::endl;
        break;
      }
    }
  }
  TCanvas *cFlow = new TCanvas(Form("cFlow_%s_v%d_%d", particles[particleType].c_str(), Vn, multclass), "Flow", 800, 600);
  flow->GetXaxis()->SetTitle("#font[52]{p}_{T} (GeV/#font[52]{c})");
  flow->GetYaxis()->SetTitle(Form("#font[52]{v}_{%i}", Vn));
  flow->SetTitle(Form("%s #font[52]{v}_{%i} vs #font[52]{p}_{T}", particleslabel[particleType].c_str(), Vn));
  flow->GetXaxis()->SetTitleSize(0.048);
  flow->GetYaxis()->SetTitleSize(0.048);
  flow->GetXaxis()->SetLabelSize(0.042);
  flow->GetYaxis()->SetLabelSize(0.042);
  flow->GetXaxis()->SetTitleOffset(1.05);
  flow->GetYaxis()->SetTitleOffset(1.25);
  flow->SetMarkerStyle(kFullCircle);
  flow->SetMarkerSize(1.25);
  flow->SetMarkerColor(kBlack);
  flow->SetLineColor(kBlack);
  flow->SetLineWidth(2);
  flow->SetFillStyle(0);

  TPaveText *tpave = new TPaveText();
  Plotter::SetPaveText(tpave, 42, 0.045, 0, 0, 33, 0, 0.58, 0.95, 0.70, 0.90);
  tpave->AddText(Form("Centrality %s", multiplicityPave[multclass].Data()));
  gPad->SetLeftMargin(0.16);
  gPad->SetBottomMargin(0.14);
  gPad->SetTopMargin(0.10);
  flow->Draw("AP");
  tpave->Draw("same");
  cFlow->SaveAs(Form("/home/mima/下载/Macros/analysisresult/flow/strange_flow_mult_%s_%s_v%s.png",
                     multiplicityPave[multclass].Data(), particles[particleType].c_str(), vn.c_str()));

  return std::make_pair(flow, flowerror);
}

TH1F *GetBackgroundHist(TH1F *hist) {
  // ---> options for extracting the UE

  // n.b. like this the extraction will still depend on bin width
  //      could be explored better

  // option 1: the neighbourhood (two bins) of pi/2
  std::vector<int> option1bins = {hist->FindBin(0.5f * TMath::Pi() - 1e-5f), hist->FindBin(0.5f * TMath::Pi() + 1e-5f)};

  // option 2: the neighbourhood (two bins) of -pi/2 and +3pi/2
  std::vector<int> option2bins = {hist->FindBin(1.5f * TMath::Pi() - 1e-5f), hist->FindBin(-0.5f * TMath::Pi() + 1e-5f)};

  // option 3: the combination of option 1 and 2
  std::vector<int> option3bins = {hist->FindBin(0.5f * TMath::Pi() - 1e-5f), hist->FindBin(0.5f * TMath::Pi() + 1e-5f), hist->FindBin(1.5f * TMath::Pi() - 1e-5f), hist->FindBin(-0.5f * TMath::Pi() + 1e-5f)};

  // option 4: actual minimum bin (classical)
  std::vector<int> option4bins = {hist->GetMinimumBin()};

  Double_t value = 0;
  Double_t err = 0;
  Double_t minimum = 0;
  std::vector chosenOption = option3bins;

  for (size_t i = 0; i < chosenOption.size(); i++) {
    // one of the four options above
    value += hist->GetBinContent(chosenOption[i]);
    err += TMath::Power(hist->GetBinError(chosenOption[i]), 2);
  }
  err = TMath::Sqrt(err);
  value = value / chosenOption.size();
  err = err / chosenOption.size();

  TH1F *bckg = (TH1F *)hist->Clone();
  for (size_t iPhi = 1; iPhi < hist->GetXaxis()->GetNbins() + 1; iPhi++) {
    bckg->SetBinContent(iPhi, value);
    bckg->SetBinError(iPhi, err);
  }
  // cout<<err/value<<endl;
  return bckg;
}
//____________________________________________________________________
TH1F *GetBackgroundLongRange(TH1F *hist, TH2F *hist2d) {

  hist2d->GetXaxis()->SetRangeUser(-1.5, -1.1);
  TH1F *projLeft = (TH1F *)hist2d->ProjectionY();

  hist2d->GetXaxis()->SetRangeUser(1.1, 1.5);
  TH1F *projRight = (TH1F *)hist2d->ProjectionY();

  TH1F *histBckg = (TH1F *)projLeft->Clone();
  histBckg->Add(projRight);

  TH1F *fHistZyam = GetBackgroundHist(hist);

  histBckg->Scale(hist->GetBinContent(36) / histBckg->GetBinContent(36));
  // for (size_t i = 16; i < histBckg->GetXaxis()->GetNbins(); i++) {
  //   histBckg->SetBinContent(i+1,fHistZyam->GetBinContent(i+1));
  //   histBckg->SetBinError(i+1,fHistZyam->GetBinError(i+1));
  // }
  // histBckg->Scale(hist->GetBinContent(17)/histBckg->GetBinContent(17));

  return histBckg;
}
//____________________________________________________________________
TH1F *GetBackgroundFlow(TH1F *hist, Int_t part, Double_t meanPtTrigg, Double_t ptAssoc, TFile *fileFlow, TFile *fileFlow_v3, Bool_t include_v3) {

  // Int_t bins[8]={1,2,3,4,33,34,35,36};
  Int_t bins[6] = {1, 2, 3, 16, 17, 18};
  Double_t value = 0;

  for (size_t i = 0; i < 6; i++) {
    value += hist->GetBinContent(bins[i]);
  }
  value = value / 6;

  TGraphErrors *trigg = (TGraphErrors *)fileFlow->Get("v2_charged");
  TGraphErrors *assoc;
  if (part == 0)
    assoc = (TGraphErrors *)fileFlow->Get("v2_K0_Combined");
  else if (part == 1)
    assoc = (TGraphErrors *)fileFlow->Get("v2_Lambda_Combined");
  else if (part == 4)
    assoc = (TGraphErrors *)fileFlow->Get("v2_Pion_Combined");
  else {
    cout << "ERROR!! Cascade v2 not available!!! ";
    return 0x0;
  }

  TF1 *bcgkFunction;
  if (include_v3) {
    TGraphErrors *trigg_v3 = (TGraphErrors *)fileFlow_v3->Get("v3_charged");
    TGraphErrors *assoc_3;
    if (part == 0)
      assoc_3 = (TGraphErrors *)fileFlow_v3->Get("v3_K0_Combined");
    else if (part == 1)
      assoc_3 = (TGraphErrors *)fileFlow_v3->Get("v3_Lambda_Combined");
    else if (part == 4)
      assoc_3 = (TGraphErrors *)fileFlow_v3->Get("v3_Pion_Combined");
    else {
      cout << "ERROR!! Cascade v2 not available!!! ";
      return 0x0;
    }

    bcgkFunction = new TF1("bcgkFunction", "[0]*(1+2*[1]*([2]*TMath::Cos(2*x)+[3]*TMath::Cos(3*x)))", -TMath::Pi() / 2, 3 / 2 * TMath::Pi());
    bcgkFunction->SetParameter(0, value);

    bcgkFunction->SetParameter(1, trigg->Eval(meanPtTrigg));
    cout << assoc->Eval(ptAssoc) << endl;
    bcgkFunction->SetParameter(2, assoc->Eval(ptAssoc));
    bcgkFunction->SetParameter(3, assoc_3->Eval(ptAssoc));
  } else {
    bcgkFunction = new TF1("bcgkFunction", "[0]*(1+2*[1]*[2]*TMath::Cos(2*x))", -TMath::Pi() / 2, 3 / 2 * TMath::Pi());
    cout << value << endl;
    cout << trigg->Eval(meanPtTrigg) << endl;
    bcgkFunction->SetParameter(0, value);

    bcgkFunction->SetParameter(1, trigg->Eval(meanPtTrigg));
    cout << assoc->Eval(ptAssoc) << endl;
    bcgkFunction->SetParameter(2, assoc->Eval(ptAssoc));
  }

  TH1F *bckg = (TH1F *)hist->Clone();

  for (Int_t i = 0; i < bckg->GetXaxis()->GetNbins(); i++) {
    bckg->SetBinContent(i + 1, bcgkFunction->Eval(bckg->GetBinCenter(i + 1)));
  }
  return bckg;
}
Double_t flowFunc(Double_t *x, Double_t *par) {
  return par[0] * (1. + 2. * par[1] * TMath::Cos(2. * x[0]) + 2. * par[2] * TMath::Cos(3. * x[0]));
}
Double_t SignalAndFlowFunc(Double_t *x, Double_t *par) {
  const double nearG = par[3] * TMath::Gaus(x[0], 0., par[4], kFALSE);
  const double awayG = par[5] * TMath::Gaus(x[0] - TMath::Pi(), 0., par[6], kFALSE);
  return nearG + awayG + flowFunc(x, par);
}
