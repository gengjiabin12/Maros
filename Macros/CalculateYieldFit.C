#include "Plotter.h"
#include <iostream>
#include "TFile.h"
#include "TMath.h"

TH1F *GetBackgroundHist(TH1F *hist);
TH1F *GetBackgroundLongRange(TH1F *hist, TH2F *hist2d);
TH1F *GetBackgroundFlow(TH1F *hist, Int_t part, Double_t meanPtTrigg, Double_t ptAssoc, TFile *fileFlow, TFile *fileFlow_v3, Bool_t include_v3);
TF1 *getflow(TFile *fileflow, float pt, int Vn, Int_t multclass, int particleType);
TF1 *getflowhadron(TFile *fileflow, float pt, int Vn, Int_t multclass, int particleType);
TGraphAsymmErrors *getflowhist(TFile *fileflow, float pt, int Vn, Int_t multclass, int particleType, bool isHadron = false);

void CalculateYieldFit(Int_t part = 0, Int_t ptTriggBin = 2, Int_t multClass = 1, Int_t bckg = 0, Int_t itype = 0, bool closuretest = false, TString resultfolder = "26.3.16pbpbCorr_k0s635214")
{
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
  TString multOrcent[] = {"Multiplicity", "Centrality"};
  bool doFeedDownCorrection = false;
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
  TString particleName[] = {"K0s", "Lambda", "AntiLambda", "Xi", "Omega"};
  TString variationTypes[] = {"Default", "K0Loose", "K0Tight", "MassTight", "MassLoose", "PVAcceptanceTight", "TPCcrossedRowsTriggerTight", "TPCcrossedRowsAssociatedTight", "TriggDCATight", "TPCPIDTight", "TPCPIDLoose", "UESubtraction", "DeltaEtaTight", "MaterialBudget"};
  TString name[] = {"K0Short", "Lambda", "AntiLambda", "XiMinus", "XiPlus", "OmegaMinus", "OmegaPlus", "Pion"};
  TString finalNames[] = {"K_{S}^{0}", "(#Lambda+#bar{#Lambda})", "(#Xi^{+}+#Xi^{-})", "(#Omega^{+}+#Omega^{-})", "#pi^{+}+#pi^{-}"};
  TString nameSave[] = {"K0s", "Lambda", "AntiLambda", "Omega", "Pion"};
  // TString multiplicityNames[]={"MB","0_0.01Mult","0.01_1Mult","1_10Mult","10_20Mult","20_30Mult","30_40Mult","40_50Mult","50_70Mult","70_100Mult"};
  TString multiplicityNames[] = {"MB", "0_5Mult", "5_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  TString multiplicityPave[] = {"MB", "0-5%", "5-10%", "10-20%", "20-30%", "30-40%", "40-50%", "50-70%", "70-100%"};
  TString nameBackground[] = {"flat", "long_range", "flow_modulation_v2", "flow_modulation_v3"};
  Double_t etaRange = 1;
  double nearwidth = 1;
  double awaywidth = 1.2;
  if (itype == 12)
    etaRange = 1.05;
  Double_t scaleFactor = 1;

  TFile *sfileFlow = new TFile("../analysisresult/flow/strange.root");
  TFile *hfileFlow = new TFile("../analysisresult/flow/hadron.root");
  TFile *fitedflow = new TFile("/home/mima/下载/Macros/analysisresult/flow/fitflow.root", "recreate");

  TF1 *sfv2 = getflow(sfileFlow, 1, 2, multClass, part);
  TF1 *sfv3 = getflow(sfileFlow, 1, 3, multClass, part);

  TGraphAsymmErrors *sfv2hist = getflowhist(sfileFlow, 1, 2, multClass, part, false);
  TGraphAsymmErrors *sfv3hist = getflowhist(sfileFlow, 1, 3, multClass, part, false);
  TGraphAsymmErrors *hfv2hist = getflowhist(sfileFlow, 1, 2, multClass, part, true);
  TGraphAsymmErrors *hfv3hist = getflowhist(sfileFlow, 1, 3, multClass, part, true);

  TF1 *hfv2 = getflowhadron(hfileFlow, 1, 2, multClass, 2);
  TF1 *hfv3 = getflowhadron(hfileFlow, 1, 3, multClass, 2);
  TFile *fFile[3];
  TFile *fFile2[3];
  TString InvMassRanges[] = {"Signal", "LeftBg", "RightBg"};
  // TString InvMassRanges[] = {"p"};
  Int_t nFile = sizeof(InvMassRanges) / sizeof(TString);

  for (Int_t i = 0; i < nFile; i++)
  {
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
  TH3F *histTriggers3;
  TH1F *histPvz;
  // 读取文件
  if (part <= 2)
  {
    if (itype == 0 || itype == 5 || itype > 10)
    {
      if (closuretest)
      {
        std::cout << "Closure test mode: mc" << std::endl;
        histTriggers3 = (TH3F *)fFileTrigger->Get(Form("h-strange-correlation%s/ClosureTest/hTrigger", idStr.c_str()));
        histTriggers3->GetYaxis()->SetRange(1, histTriggers3->GetYaxis()->GetNbins());
        histTriggers = (TH2F *)histTriggers3->Project3D("zx");
        histTriggers->Write();
      }
      else
        histTriggers = (TH2F *)fFileTrigger->Get(Form("h-strange-correlation%s/sameEvent/TriggerParticlesV0", idStr.c_str()));
    }
    else
    {
      histTriggers = (TH2F *)fFileTrigger->Get(Form("h-strange-correlation%s_%s/sameEvent/TriggerParticlesV0", idStr.c_str(), variationTypes[itype].Data()));
    }
  }
  else if (part < 4)
    histTriggers = (TH2F *)fFileTrigger->Get(Form("h-strange-correlation%s/sameEvent/TriggerParticlesCascade", idStr.c_str()));
  else
    histTriggers = (TH2F *)fFileTrigger->Get(Form("h-strange-correlation%s/sameEvent/TriggerParticlesPion", idStr.c_str()));
  // 计算scale因子
  if (itype == 5)
  {
    histPvz = (TH1F *)fFileTrigger->Get(Form("h-strange-correlation%s/EventQA/hPvz", idStr.c_str()));
    scaleFactor = histPvz->Integral(histPvz->FindBin(-8 + 1e-5f), histPvz->FindBin(8 - 1e-5f)) / histPvz->Integral(histPvz->FindBin(-10 + 1e-5f), histPvz->FindBin(10 - 1e-5f));
  }

  if (itype == 12)
    scaleFactor = 1.1 / 1.05;

  Double_t ptTriggBins[] = {8, 15};
  if (multClass > 0)
  {
    // histTriggers->GetXaxis()->SetRangeUser(8, 15);
    histTriggers->GetYaxis()->SetRange(multClass, multClass);
  }
  else
  {
    // histTriggers->GetXaxis()->SetRangeUser(8, 15);
    histTriggers->GetYaxis()->SetRange(1, histTriggers->GetYaxis()->GetNbins());
  }
  TH1F *hist1DTriggers = (TH1F *)histTriggers->ProjectionX();
  Float_t nTrigg = 1;
  double nTriggErr = 0.;

  fFileTrigger = new TFile(Form("../analysisresult/%s/AnalysisResults.root", resultfolder.Data()));
  TH1C *axes[2] = {(TH1C *)fFileTrigger->Get(Form("h-strange-correlation%s/axes/hPtAssocAxis", idStr.c_str())),
                   (TH1C *)fFileTrigger->Get(Form("h-strange-correlation%s/axes/hPtTriggerAxis", idStr.c_str()))};
  if (!axes[1])
  {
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
  nTrigg = hist1DTriggers->IntegralAndError(histTriggers->GetXaxis()->FindBin(ptTriggBins[0]), histTriggers->GetXaxis()->FindBin(ptTriggBins[1]) - 1e-5f, nTriggErr);
  const Int_t nPtBins = 5;
  const Int_t largenPtBins = 9;
  Double_t ptBins[] = {1., 2., 3., 4., 6., 8.};
  TH2D *fHistCorrected[largenPtBins][3];
  TH1F *fHistCorrectedProjection[largenPtBins];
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
  hist1DTriggers->Write();

  // TF1 *func_all = new TF1("func_all", "[7]+[4]*TMath::Exp(-0.5*((x+TMath::Pi())/[6])*((x+TMath::Pi())/[6]))+[1]*TMath::Exp(-0.5*((x-[2])/[3])*((x-[2])/[3])) + [4]*TMath::Exp(-0.5*((x-[5])/[6])*((x-[5])/[6]))+[1]*TMath::Exp(-0.5*((x+2*TMath::Pi())/[3])*((x+2*TMath::Pi())/[3]))", -1. / 2. * TMath::Pi(), +3. / 2. * TMath::Pi());
  TF1 *func_all = new TF1("func_all", "[7]+[1]*TMath::Exp(-0.5*(x/[3])*(x/[3])) + [4]*TMath::Exp(-0.5*((x-TMath::Pi())/[6])*((x-TMath::Pi())/[6]))", -1. / 2. * TMath::Pi() + 1e-5, +3. / 2. * TMath::Pi() - 1e-5);
  // TF1 *func_all = new TF1(
  //     "func_all",
  //     "[7]"                                                                                                                                    // 常数背景
  //     "+ [1]*TMath::Exp(-0.5*(x/[3])*(x/[3])) + [2]*TMath::Exp(-0.5*(x/[5])*(x/[5]))"                                                          // 第一个双高斯
  //     "+ [4]*TMath::Exp(-0.5*((x-TMath::Pi())/[6])*((x-TMath::Pi())/[6])) + [8]*TMath::Exp(-0.5*((x-TMath::Pi())/[9])*((x-TMath::Pi())/[9]))", // 第二个双高斯
  //     -0.5 * TMath::Pi() + 1e-5,
  //     1.5 * TMath::Pi() - 1e-5);
  func_all->SetParameter(1, 1);

  func_all->FixParameter(2, 0);         // 第1个高斯函数的x0
  func_all->SetParLimits(2, -0.3, 0.3); // 限制第1个高斯函数的x0在-0.1到0.1之内
  func_all->SetParameter(4, 1);

  func_all->FixParameter(5, TMath::Pi()); // 第2个高斯函数的x0
  func_all->SetParLimits(5, TMath::Pi() - 0.3, TMath::Pi() - 0.3);
  func_all->SetParameter(3, 1); // 设置参数3的初始值为1
  func_all->SetParLimits(3, 0.13, 0.8);
  // func_all->SetParameter(6, 1);
  func_all->SetParLimits(6, 0.4, 1.2);
  TCanvas *c2 = new TCanvas("c2", "c2", 9000, 4000);
  c2->Divide(3, 2);
  int nfile = closuretest ? 1 : 3;

  for (Int_t iPt = ptassonbin[0]; iPt < ptassonbin[1]; iPt++)
  {
    TCanvas *c1 = Plotter::CreateCanvas("c1");
    for (Int_t iFile = 0; iFile < nfile; iFile++)
    { // side-band subtraction
      fHistCorrected[iPt][iFile] = (TH2D *)fFile[iFile]->Get(Form("fHistCorrected_%s_pt%d_ptTrigg%d",
                                                                  name[particleType].Data(), iPt, ptTriggBin));
      if (part > 0 && part < 4)
        fHistCorrected[iPt][iFile]->Add((TH2F *)fFile2[iFile]->Get(Form("fHistCorrected_%s_pt%d_ptTrigg%d",
                                                                        name[particleType + 1].Data(), iPt, ptTriggBin)));
      std::cout << "处理文件: " << iFile << ";" << iPt << std::endl;
      if (iFile > 0)
        fHistCorrected[iPt][0]->Add(fHistCorrected[iPt][iFile], -1);
    }
    if (iPt > 0 && iPt < 6)
    {

      c2->cd(iPt);
      // 下面是画mixevent的图
      fHistCorrected[iPt][0]->GetZaxis()->SetMaxDigits(2);
      fHistCorrected[iPt][0]->SetTitle(Form("Signal-SideBand centrality %s,%g < p_{T}^{trigg} < %g GeV/#font[12]{c}, %g < p_{T}^{assoc} < %g GeV/#font[12]{c}", multiplicityPave[multClass].Data(),
                                            axisPtTrig->GetBinLowEdge(ptTriggBin), axisPtTrig->GetBinUpEdge(ptTriggBin), axisPtasso->GetBinLowEdge(iPt), axisPtasso->GetBinUpEdge(iPt)));
      fHistCorrected[iPt][0]->DrawCopy("surf2");
      fHistCorrected[iPt][0]->DrawCopy("surf same");
    }
    c1->cd();
    fHistCorrected[iPt][0]->Write();
    fHistCorrected[iPt][0]->GetXaxis()->SetRangeUser(-etaRange, etaRange);

    fHistCorrectedProjection[iPt] = (TH1F *)fHistCorrected[iPt][0]->ProjectionY();
    float rebins = 1;
    if (rebins != 1)
      fHistCorrectedProjection[iPt]->RebinX(rebins);
    TH1F *fHistCorrectedProjectionClone = (TH1F *)fHistCorrectedProjection[iPt]->Clone();
    float guiyi = fHistCorrected[iPt][0]->GetYaxis()->GetBinWidth(2) * rebins;
    for (int i = 1; i <= fHistCorrectedProjectionClone->GetNbinsX(); i++)
    {
      fHistCorrectedProjectionClone->SetBinContent(i, nTrigg);
      // fHistCorrectedProjectionClone->SetBinError(i, nTriggErr);
    }
    fHistCorrectedProjectionClone->Scale(guiyi);
    fHistCorrectedProjection[iPt]->Divide(fHistCorrectedProjectionClone);
    std::cout << "归一化因子：" << nTrigg << std::endl;

    TH1F *fHistCorrectedProjectionclone = (TH1F *)fHistCorrectedProjection[iPt]->Clone();
    fHistCorrectedProjectionclone->GetXaxis()->SetRangeUser(TMath::Pi(), 1.5 * TMath::Pi());
    float awayhigh = fHistCorrectedProjectionclone->GetMaximum() - fHistCorrectedProjectionclone->GetMinimum();
    float top = fHistCorrectedProjection[iPt]->GetMaximum();
    float bottom = fHistCorrectedProjection[iPt]->GetMinimum();
    float high = top - bottom;
    func_all->SetParLimits(1, 0.5 * high, high); // nearside
    // func_all->SetParLimits(4, 0.86 * awayhigh, awayhigh); // awayside
    func_all->SetParLimits(7, bottom, bottom + high / 10);

    TFitResultPtr fitresult = fHistCorrectedProjection[iPt]->Fit("func_all", "ns");
    Plotter::SetHist(fHistCorrectedProjection[iPt], "", 20, kBlack, 0.7);
    Plotter::SetHistAxes(fHistCorrectedProjection[iPt], "#Delta#varphi", "#frac{1}{N_{trigg}} #frac{dN}{d#Delta#varphi}");

    fHistCorrectedProjection[iPt]->Draw();
    func_all->Draw("same");
    TF1 *flow23 = new TF1(Form("flow23_pt%d", iPt), "[0]*(1+2*[1]*TMath::Cos(2*x)+2*[2]*TMath::Cos(3*x))", -TMath::Pi() / 2, 3 * TMath::Pi() / 2);
    float ptMid = fHistNear->GetBinCenter(iPt - ptassonbin[0] + 1);

    double par0 = func_all->GetParameter(7);
    double par0err = func_all->GetParError(7);
    double par1 = sfv2hist->Eval(ptMid) * hfv2->Eval(10);
    double par2 = sfv3hist->Eval(ptMid) * hfv3->Eval(8);
    std::cout << "ptMid: " << ptMid << " par1: " << sfv2hist->Eval(ptMid) << " par2: " << sfv3hist->Eval(ptMid) << " hfv2: " << hfv2->Eval(10) << " hfv3: " << hfv3->Eval(8) << std::endl;

    flow23->SetParameter(0, par0);
    flow23->SetParameter(1, par1);
    flow23->SetParameter(2, par2);
    // flow23->SetParError(0, par0);
    // flow23->SetParError(1, par1);
    // flow23->SetParError(2, par2);
    flow23->SetLineColor(kBlue);
    if (!isPPRef)
    {
      flow23->Draw("same");
    }

    double xminnear = -nearwidth;
    double xmaxnear = nearwidth;
    double xminaway = TMath::Pi() - awaywidth;
    double xmaxaway = TMath::Pi() + awaywidth;

    double integralnear = flow23->Integral(xminnear, xmaxnear);
    double integralaway = flow23->Integral(xminaway, xmaxaway);

    Double_t chi2 = fitresult->Chi2() / func_all->GetNDF();
    TPaveText *pave = new TPaveText();
    Plotter::SetPaveText(pave, 42, 0.05, 0, 0, 33, 0, 0.55, 0.97, 0.5, 0.95);

    // pave->AddText("ALICE, Work in Progress");
    if (isPPRef)
    {
      pave->AddText("PPref, 5.36 TeV");
    }
    else
    {
      pave->AddText("PbPb, 5.36 TeV");
    }
    pave->AddText(Form("%s", multiplicityPave[multClass].Data()));
    pave->AddText(Form("h-%s", finalNames[part].Data()));
    pave->AddText(Form("%g < #font[12]{p}^{trigg}_{T} < %g GeV/#font[12]{c}", axisPtTrig->GetBinLowEdge(ptTriggBin), axisPtTrig->GetBinUpEdge(ptTriggBin)));
    pave->AddText(Form("%g < #font[12]{p}^{assoc}_{T} < %g GeV/#font[12]{c}", axisPtasso->GetBinLowEdge(iPt), axisPtasso->GetBinUpEdge(iPt)));
    pave->AddText(Form("#chi^{2}/NDF=%f", chi2));
    pave->AddText(Form("|#Delta#eta| < %.1f", etaRange));
    pave->Draw("same");

    fHistCorrectedProjection[iPt]->SetName(Form("phiProj_withBckg_pT%d", iPt));
    fHistCorrectedProjection[iPt]->Write();
    bool substractFlow = 1;
    bool caculateyieldbyfit = 1;
    if (bckg == 0 && !caculateyieldbyfit)
    {
      fHistBckg[iPt] = GetBackgroundHist(fHistCorrectedProjection[iPt]);
      fHistBckg[iPt]->SetName(Form("underlying_ev_pT%d", iPt));
      fHistBckg[iPt]->Write();
      yield_UE[iPt] = fHistBckg[iPt]->IntegralAndError(fHistBckg[iPt]->GetXaxis()->GetFirst(), fHistBckg[iPt]->GetXaxis()->GetLast(), yield_UE_error[iPt], "width");
    }
    c1->SaveAs(Form("../analysisresult/%s/Plots/Fits/%s/DeltaPhiFitNoBg%s_ptass%i_%s_ptTrigg_%g.png",
                    resultfolder.Data(), particleName[part].Data(),
                    ct.c_str(), iPt, multiplicityNames[multClass].Data(), ptTriggBins[0]));
    delete c1;

    if (isPPRef)
    {
      substractFlow = 0;
      std::cout << "ppref不进行flow减法" << std::endl;
    }
    if (!caculateyieldbyfit)
    {
      fHistCorrectedProjection[iPt]->Add(fHistBckg[iPt], -1);
      fHistCorrectedProjection[iPt]->SetName(Form("phiProj_noBckg_pT%d", iPt));
      fHistCorrectedProjection[iPt]->Write();
    }

    if (caculateyieldbyfit)
    {
      yields[0][iPt] = func_all->Integral(xminnear, xmaxnear);
      yields[1][iPt] = func_all->Integral(xminaway, xmaxaway);
      yields_err[0][iPt] = func_all->IntegralError(xminnear, xmaxnear, fitresult->GetParams(), fitresult->GetCovarianceMatrix().GetMatrixArray(), 0.001);
      yields_err[1][iPt] = func_all->IntegralError(xminaway, xmaxaway, fitresult->GetParams(), fitresult->GetCovarianceMatrix().GetMatrixArray(), 0.001);
      TH1D *fHistBckg = (TH1D *)fHistCorrectedProjection[iPt]->Clone();
      for (int i = 1; i <= fHistBckg->GetNbinsX(); i++)
      {
        double content = 0;
        if (substractFlow)
        {
          content = flow23->Eval(fHistBckg->GetBinCenter(i));
        }
        else
        {
          content = par0;
        }
        fHistBckg->SetBinContent(i, content);
        fHistBckg->SetBinError(i, par0err);
      }
      fHistBckg->SetName(Form("underlying_ev_pT%d", iPt));
      fHistBckg->Write();
      fHistCorrectedProjection[iPt]->Add(fHistBckg, -1);
      fHistCorrectedProjection[iPt]->SetName(Form("phiProj_noBckg_pT%d", iPt));
      fHistCorrectedProjection[iPt]->Write();
    }
    else
    {
      yields[0][iPt] = fHistCorrectedProjection[iPt]->IntegralAndError(fHistCorrectedProjection[iPt]->FindBin(xminnear), fHistCorrectedProjection[iPt]->FindBin(xmaxnear), yields_err[0][iPt], "width");
      yields[1][iPt] = fHistCorrectedProjection[iPt]->IntegralAndError(fHistCorrectedProjection[iPt]->FindBin(xminaway), fHistCorrectedProjection[iPt]->FindBin(xmaxaway), yields_err[1][iPt], "width");
    }
    if (substractFlow)
    {
      yields[0][iPt] -= integralnear;
      yields[1][iPt] -= integralaway;
    }
    if (isPPRef && caculateyieldbyfit)
    {
      yields[0][iPt] -= par0 * (xmaxnear - xminnear);
      yields[1][iPt] -= par0 * (xmaxaway - xminaway);
    }
    fHistAway->SetBinContent(iPt, scaleFactor * yields[1][iPt] / (fHistAway->GetXaxis()->GetBinWidth(iPt)));
    fHistAway->SetBinError(iPt, scaleFactor * yields_err[1][iPt] / (fHistAway->GetXaxis()->GetBinWidth(iPt)));
    fHistNear->SetBinContent(iPt, scaleFactor * yields[0][iPt] / (fHistNear->GetXaxis()->GetBinWidth(iPt)));
    fHistNear->SetBinError(iPt, scaleFactor * yields_err[0][iPt] / (fHistNear->GetXaxis()->GetBinWidth(iPt)));
  }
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
  fHistNear->GetYaxis()->SetRangeUser(0.9 * minY, 1.1 * maxY);

  TH1D *iHistNear = (TH1D *)fHistNear->Clone();
  TH1D *iHistAway = (TH1D *)fHistAway->Clone();
  iHistAway->Divide(fHistNear);
  iHistAway->GetXaxis()->SetRangeUser(1, 8);
  fHistAway->GetXaxis()->SetRangeUser(1, 8);
  fHistNear->GetXaxis()->SetRangeUser(1, 8);
  fHistNear->DrawCopy("");
  fHistAway->DrawCopy("p same");
  // TCanvas *cue = new TCanvas("c2", "", 800, 500);
  // fHistUE->GetXaxis()->SetRangeUser(1, 8);
  // fHistUE->Draw("");
  // cue->SaveAs(Form("../analysisresult/%s/Plots/Yields/%s/%s/Corrected/YieldUEFit_%s_%s_fullrangePeak_11_%s_ptTrigg%d.png",
  //                  resultfolder.Data(), nameSave[part].Data(), variationTypes[itype].Data(),
  //                  nameSave[part].Data(), multiplicityNames[multClass].Data(), nameBackground[bckg].Data(), ptTriggBin));
  // delete cue;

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
  if (isPPRef)
  {
    pave->AddText("PPref, 5.36 TeV");
  }
  else
  {
    pave->AddText("PbPb, 5.36 TeV");
  }
  pave->AddText(Form("%s", multiplicityPave[multClass].Data()));
  pave->AddText(Form("h-%s", finalNames[part].Data()));
  pave->AddText(Form("%g < #font[52]{p}^{trigg}_{T} < %g GeV/#font[52]{c}", axisPtTrig->GetBinLowEdge(ptTriggBin), axisPtTrig->GetBinUpEdge(ptTriggBin)));
  pave->AddText(Form("|#Delta#eta| < %.1f", etaRange));
  pave->Draw("same");

  TLegend *leg = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45, 0.05);

  leg->AddEntry(fHistNear, Form("Near-side, |#Delta#varphi|<%.1f", nearwidth), "pl");
  leg->AddEntry(fHistAway, Form("Away-side, |#Delta#varphi-#pi|<%.1f", awaywidth), "pl");
  // leg->AddEntry(fHistUE, "Underlying event #times 1/50", "pl");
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

  c2->SaveAs(Form("../analysisresult/%s/Plots/%s2D/S-B/S-B%s_%s_ptTrigg_%g.png",
                  resultfolder.Data(), name[part].Data(), ct.c_str(), multiplicityNames[multClass].Data(), ptTriggBins[ptTriggBin]));
  delete c2;
  fFileNew->Close();
}

TF1 *getflow(TFile *fileflow, float pt, int Vn, Int_t multclass, int particleType)
{
  std::string vn = std::to_string(Vn);
  TGraphAsymmErrors *flow = 0;
  TDirectory *rootDir = fileflow->GetDirectory("/");
  TList *keys = rootDir->GetListOfKeys();
  TIter next(keys);
  TKey *key;
  std::string particles[] = {"K0S", "LAMBDA"};
  std::string yAxisLabel = particles[particleType] + "_v" + vn + "_05";
  TF1 *flowfit = new TF1("flowfit", "[0] * TMath::Landau(x, [1], [2]) + [3]+[4]*x+[5]*x*x + [6]*x*x*x", 0, 16);
  TCanvas *cFlow = new TCanvas("cFlow", "Flow", 800, 600);
  while ((key = (TKey *)next()))
  {
    TString dirName = key->GetName();
    TGraphAsymmErrors *flowt = (TGraphAsymmErrors *)fileflow->Get(Form("%s/Graph1D_y1", dirName.Data()));
    TString yTitle = flowt->GetYaxis()->GetTitle();

    if (yTitle.Contains(yAxisLabel.c_str()))
    {
      flow = flowt;
      std::cout << "  Found matching graph with y-title: " << yTitle.Data() << std::endl;
      break;
    }
  }
  // flow->GetXaxis()->SetRangeUser(1, 16);
  flowfit->SetParameters(0, 0.37);
  flowfit->SetParLimits(0, 0.1, 0.5);
  flowfit->SetParameters(1, 3.2);
  flowfit->SetParLimits(1, 2, 3);
  flowfit->SetParameters(2, 1.5);
  flowfit->SetParLimits(2, 1, 4);
  flowfit->SetParameters(3, 0);
  flowfit->SetParameters(4, 0);
  flowfit->SetParameters(5, 0);
  flowfit->SetParameters(6, 0);
  flow->Fit(flowfit, "R");
  Double_t chi2 = flowfit->GetChisquare() / flowfit->GetNDF();
  TPaveText *tpave = new TPaveText();
  Plotter::SetPaveText(tpave, 42, 0.05, 0, 0, 33, 0, 0.55, 0.95, 0.65, 0.95);
  tpave->AddText(Form("#chi^{2}/ndf = %.2f", chi2));
  tpave->AddText(Form("K0s v%i", Vn));
  flow->SetName(Form("K0s v%i", Vn));
  flow->Draw("AP");
  tpave->Draw("same");
  cFlow->SaveAs(Form("/home/mima/下载/Macros/analysisresult/flow/strange_flowFit_pt_%f_%s_v%s.png",
                     pt, particles[particleType].c_str(), vn.c_str()));
  flow->Write();
  delete cFlow;
  return flowfit;
}
TF1 *getflowhadron(TFile *fileflow, float pt, int Vn, Int_t multclass, int particleType)
{
  TFile *fFile = new TFile(Form("/home/mima/下载/Macros/analysisresult/flow/hadron_flowFit_pt_%f_hadron_v%i.png", pt, Vn));
  std::string vn = std::to_string(Vn);
  TF1 *flowfit = new TF1("flowfit", "[0] * TMath::Landau(x, [1], [2]) + [3]+[4]*x+[5]*x*x", 0, 16);
  int table = Vn == 2 ? 15 : 17;
  TGraphAsymmErrors *flowhadron = 0;
  flowhadron = (TGraphAsymmErrors *)fileflow->Get(Form("Table %d/Graph1D_y1", table));
  TCanvas *cFlow = new TCanvas("cFlow", "Flow", 800, 600);
  // flowhadron->GetXaxis()->SetRangeUser(1, 16);
  flowfit->SetParameters(0, 0.37);
  flowfit->SetParLimits(0, 0.1, 0.5);
  flowfit->SetParameters(1, 4);
  flowfit->SetParLimits(1, 2, 3);
  flowfit->SetParameters(2, 1.5);
  flowfit->SetParLimits(2, 1, 6);
  flowfit->SetParameters(3, 0);
  flowfit->SetParameters(4, 0);
  flowfit->SetParameters(5, 0);
  flowfit->SetParLimits(5, -2, 0);
  // flowfit->SetParameters(6, 0);
  float limit = 0.0001;
  flowfit->SetParLimits(6, 0.009 * limit, limit);
  flowhadron->Fit(flowfit, "R");
  Double_t chi2 = flowfit->GetChisquare() / flowfit->GetNDF();
  TPaveText *tpave = new TPaveText();
  Plotter::SetPaveText(tpave, 42, 0.05, 0, 0, 33, 0, 0.55, 0.95, 0.65, 0.95);
  tpave->AddText(Form("#chi^{2}/ndf = %.2f", chi2));
  tpave->AddText(Form("Hadron v%i", Vn));
  flowhadron->SetName(Form("hadron v%i", Vn));
  flowhadron->Draw("AP");
  tpave->Draw("same");
  cFlow->SaveAs(Form("/home/mima/下载/Macros/analysisresult/flow/hadron_flowFit_pt_%f_hadron_v%i.png",
                     pt, Vn));
  flowhadron->Write();
  delete cFlow;
  return flowfit;
}
TGraphAsymmErrors *getflowhist(TFile *fileflow, float pt, int Vn, Int_t multclass, int particleType, bool isHadron = false)
{
  std::string vn = std::to_string(Vn);
  TGraphAsymmErrors *flow = 0;
  TDirectory *rootDir = fileflow->GetDirectory("/");
  TList *keys = rootDir->GetListOfKeys();
  TIter next(keys);
  TKey *key;
  std::string particles[] = {"K0S", "LAMBDA"};
  std::string yAxisLabel = particles[particleType] + "_v" + vn + "_05";
  if (isHadron)
  {
    int table = Vn == 2 ? 15 : 17;
    flow = (TGraphAsymmErrors *)fileflow->Get(Form("Table %d/Graph1D_y1", table));
  }
  else
  {
    while ((key = (TKey *)next()))
    {
      TString dirName = key->GetName();
      TGraphAsymmErrors *flowt = (TGraphAsymmErrors *)fileflow->Get(Form("%s/Graph1D_y1", dirName.Data()));
      TString yTitle = flowt->GetYaxis()->GetTitle();

      if (yTitle.Contains(yAxisLabel.c_str()))
      {
        flow = flowt;
        std::cout << "  Found matching graph with y-title: " << yTitle.Data() << std::endl;
        break;
      }
    }
  }

  return flow;
}

TH1F *GetBackgroundHist(TH1F *hist)
{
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

  for (size_t i = 0; i < chosenOption.size(); i++)
  {
    // one of the four options above
    value += hist->GetBinContent(chosenOption[i]);
    err += TMath::Power(hist->GetBinError(chosenOption[i]), 2);
  }
  err = TMath::Sqrt(err);
  value = value / chosenOption.size();
  err = err / chosenOption.size();

  TH1F *bckg = (TH1F *)hist->Clone();
  for (size_t iPhi = 1; iPhi < hist->GetXaxis()->GetNbins() + 1; iPhi++)
  {
    bckg->SetBinContent(iPhi, value);
    bckg->SetBinError(iPhi, err);
  }
  // cout<<err/value<<endl;
  return bckg;
}
//____________________________________________________________________
TH1F *GetBackgroundLongRange(TH1F *hist, TH2F *hist2d)
{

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
TH1F *GetBackgroundFlow(TH1F *hist, Int_t part, Double_t meanPtTrigg, Double_t ptAssoc, TFile *fileFlow, TFile *fileFlow_v3, Bool_t include_v3)
{

  // Int_t bins[8]={1,2,3,4,33,34,35,36};
  Int_t bins[6] = {1, 2, 3, 16, 17, 18};
  Double_t value = 0;

  for (size_t i = 0; i < 6; i++)
  {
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
  else
  {
    cout << "ERROR!! Cascade v2 not available!!! ";
    return 0x0;
  }

  TF1 *bcgkFunction;
  if (include_v3)
  {
    TGraphErrors *trigg_v3 = (TGraphErrors *)fileFlow_v3->Get("v3_charged");
    TGraphErrors *assoc_3;
    if (part == 0)
      assoc_3 = (TGraphErrors *)fileFlow_v3->Get("v3_K0_Combined");
    else if (part == 1)
      assoc_3 = (TGraphErrors *)fileFlow_v3->Get("v3_Lambda_Combined");
    else if (part == 4)
      assoc_3 = (TGraphErrors *)fileFlow_v3->Get("v3_Pion_Combined");
    else
    {
      cout << "ERROR!! Cascade v2 not available!!! ";
      return 0x0;
    }

    bcgkFunction = new TF1("bcgkFunction", "[0]*(1+2*[1]*([2]*TMath::Cos(2*x)+[3]*TMath::Cos(3*x)))", -TMath::Pi() / 2, 3 / 2 * TMath::Pi());
    bcgkFunction->SetParameter(0, value);

    bcgkFunction->SetParameter(1, trigg->Eval(meanPtTrigg));
    cout << assoc->Eval(ptAssoc) << endl;
    bcgkFunction->SetParameter(2, assoc->Eval(ptAssoc));
    bcgkFunction->SetParameter(3, assoc_3->Eval(ptAssoc));
  }
  else
  {
    bcgkFunction = new TF1("bcgkFunction", "[0]*(1+2*[1]*[2]*TMath::Cos(2*x))", -TMath::Pi() / 2, 3 / 2 * TMath::Pi());
    cout << value << endl;
    cout << trigg->Eval(meanPtTrigg) << endl;
    bcgkFunction->SetParameter(0, value);

    bcgkFunction->SetParameter(1, trigg->Eval(meanPtTrigg));
    cout << assoc->Eval(ptAssoc) << endl;
    bcgkFunction->SetParameter(2, assoc->Eval(ptAssoc));
  }

  TH1F *bckg = (TH1F *)hist->Clone();

  for (Int_t i = 0; i < bckg->GetXaxis()->GetNbins(); i++)
  {
    bckg->SetBinContent(i + 1, bcgkFunction->Eval(bckg->GetBinCenter(i + 1)));
  }
  return bckg;
}
