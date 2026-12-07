#include "Plotter.h"
#include <THn.h>
#include <iostream>
#include <vector>

// 存储所有轴的bin边缘
std::vector<std::vector<double>> GetBinEdgesFromTHn(THnF *hn) {
  if (!hn)
    return {};

  int nDimensions = hn->GetNdimensions();
  std::vector<std::vector<double>> allBinEdges(nDimensions);

  for (int i = 0; i < nDimensions; i++) {
    // 获取当前轴
    TAxis *axis = hn->GetAxis(i);
    if (!axis)
      continue;

    int nBins = axis->GetNbins();
    std::vector<double> binEdges;

    // 方法A：存储所有边界（包括underflow和overflow）
    for (int j = 1; j <= nBins; j++) {
      binEdges.push_back(axis->GetBinLowEdge(j));
    }
    binEdges.push_back(axis->GetBinUpEdge(nBins)); // 最后一个上边界
    std::cout << "Axis " << i << " bin edges: ";
    for (const auto &edge : binEdges) {
      std::cout << edge << " ";
    }
    std::cout << std::endl;
    allBinEdges[i] = binEdges;
  }
  return allBinEdges;
}

void FillNewHistFromRecoByCenter(THnF *newHist, TH3 *recoHist3D) {
  if (!newHist || !recoHist3D) {
    std::cerr << "Error: Null histogram pointer!" << std::endl;
    return;
  }
  TAxis *axis0_reco = recoHist3D->GetXaxis(); // reco轴0
  TAxis *axis1_reco = recoHist3D->GetYaxis(); // reco轴1
  TAxis *axis2_reco = recoHist3D->GetZaxis(); // reco轴2 (对应new轴3)

  TAxis *axis0_new = newHist->GetAxis(0); // new轴0
  TAxis *axis1_new = newHist->GetAxis(1); // new轴1
  TAxis *axis3_new = newHist->GetAxis(3); // new轴3

  int nBins0_reco = axis0_reco->GetNbins();
  int nBins1_reco = axis1_reco->GetNbins();
  int nBins2_reco = axis2_reco->GetNbins();

  // 打印信息
  std::cout << "\n=== Filling by Bin Centers ===\n";
  std::cout << "Reco bins: " << nBins0_reco << " x " << nBins1_reco << " x "
            << nBins2_reco << std::endl;

  // 准备坐标数组 (newHist是4D)
  double coords[4] = {0, 0, 1, 0};

  // 计数器
  long long totalFilled = 0;
  long long totalSkipped = 0;

  // 遍历recoHist3D的所有bin
  for (int i0 = 1; i0 <= nBins0_reco; i0++) { // reco轴0pt
    double x_center = axis0_reco->GetBinCenter(i0);

    for (int i1 = 1; i1 <= nBins1_reco; i1++) { // reco轴1eta
      double y_center = axis1_reco->GetBinCenter(i1);

      for (int i2 = 1; i2 <= nBins2_reco; i2++) { // reco轴2cent
        double z_center = axis2_reco->GetBinCenter(i2);

        // 获取内容和误差
        double content = recoHist3D->GetBinContent(i0, i1, i2);
        double error = recoHist3D->GetBinError(i0, i1, i2);

        if (content == 0)
          continue; // 跳过空bin

        // 设置坐标 (reco轴0 -> new轴0, reco轴1 -> new轴1, reco轴2 -> new轴3)
        coords[0] = x_center; // new轴0
        coords[1] = y_center; // new轴1
        coords[3] = z_center; // new轴3 (注意索引是3)

        // 检查坐标是否在newHist的范围内
        if (coords[0] < axis0_new->GetXmin() ||
            coords[0] > axis0_new->GetXmax() ||
            coords[1] < axis1_new->GetXmin() ||
            coords[1] > axis1_new->GetXmax() ||
            coords[3] < axis3_new->GetXmin() ||
            coords[3] > axis3_new->GetXmax()) {
          totalSkipped++;
          continue;
        }
        // 找到newHist中对应的bin
        int binNew = newHist->GetBin(coords);

        if (binNew < 0) {
          totalSkipped++;
          continue;
        }
        // 累加内容和误差
        double currentContent = newHist->GetBinContent(binNew);
        double currentError = newHist->GetBinError(binNew);

        newHist->SetBinContent(binNew, currentContent + content);
        newHist->SetBinError(binNew, sqrt(currentContent + content));

        totalFilled++;
      }
    }
  }
  // 更新条目数
  newHist->SetEntries(newHist->GetEntries() + totalFilled);

  std::cout << "\n=== Filling Complete ===\n";
  std::cout << "Bins filled: " << totalFilled << std::endl;
  std::cout << "Bins skipped (out of range): " << totalSkipped << std::endl;
  std::cout << "Total entries in newHist: " << newHist->GetEntries()
            << std::endl;
}
// 将genHist3D复制两份：一份填充其bin content，另一份填充其bin error
// 注意：genHist3D的动态类型实际是TH3D（THnF::Projection返回TH3D），
// 直接Clone()会保留TH3D类型，这里改为新建真正的TH3F对象并拷贝bin内容。
void CloneHistWithContentAndError(TH3F *genHist3D, TH3F *&contentClone,
                                  TH3F *&errorClone) {
  if (!genHist3D) {
    std::cerr << "Error: Null genHist3D pointer!" << std::endl;
    contentClone = nullptr;
    errorClone = nullptr;
    return;
  }

  TAxis *ax = genHist3D->GetXaxis();
  TAxis *ay = genHist3D->GetYaxis();
  TAxis *az = genHist3D->GetZaxis();

  // 获取每个轴的bin边缘（等宽/变宽bin通用；
  // 不用GetXbins()是因为不同ROOT版本其返回类型不同：const Double_t* 或 const
  // TArrayD*）
  auto getEdges = [](const TAxis *a) -> std::vector<Double_t> {
    std::vector<Double_t> edges;
    for (int i = 1; i <= a->GetNbins(); i++)
      edges.push_back(a->GetBinLowEdge(i));
    edges.push_back(a->GetBinUpEdge(a->GetNbins()));
    return edges;
  };

  std::vector<Double_t> xe = getEdges(ax);
  std::vector<Double_t> ye = getEdges(ay);
  std::vector<Double_t> ze = getEdges(az);

  // 用相同的轴/bin结构新建真正的TH3F（不再是TH3D）
  contentClone = new TH3F(Form("%s_content", genHist3D->GetName()),
                          genHist3D->GetTitle(), ax->GetNbins(), xe.data(),
                          ay->GetNbins(), ye.data(), az->GetNbins(), ze.data());
  errorClone = new TH3F(Form("%s_error", genHist3D->GetName()),
                        genHist3D->GetTitle(), ax->GetNbins(), xe.data(),
                        ay->GetNbins(), ye.data(), az->GetNbins(), ze.data());
  // 遍历所有bin（不含underflow/overflow）
  for (int ix = 1; ix <= genHist3D->GetNbinsX(); ix++) {
    for (int iy = 1; iy <= genHist3D->GetNbinsY(); iy++) {
      for (int iz = 1; iz <= genHist3D->GetNbinsZ(); iz++) {
        // 第一份：填充genHist3D的bin content
        contentClone->SetBinContent(ix, iy, iz,
                                    genHist3D->GetBinContent(ix, iy, iz));
        // 第二份：填充genHist3D的bin error
        errorClone->SetBinContent(ix, iy, iz,
                                  genHist3D->GetBinError(ix, iy, iz));
      }
    }
  }

  // 同步条目数统计信息
  contentClone->SetEntries(genHist3D->GetEntries());
  errorClone->SetEntries(genHist3D->GetEntries());

  std::cout << "\n=== CloneGenHist3D Complete ===\n";
  std::cout << "contentClone: " << contentClone->GetName() << " ("
            << contentClone->ClassName() << ")" << std::endl;
  std::cout << "errorClone:   " << errorClone->GetName() << " ("
            << errorClone->ClassName() << ")" << std::endl;
  std::cout << "Bins: " << genHist3D->GetNbinsX() << " x "
            << genHist3D->GetNbinsY() << " x " << genHist3D->GetNbinsZ()
            << std::endl;
}

void CalculateEfficiencyNdim(int part = 0) {
  TString name[] = {"Trigger", "K0Short", "Lambda", "AntiLambda", "XiMinus", "XiPlus", "OmegaMinus", "OmegaPlus", "Pion"};
  TString finalNames[] = {"Hadron", "K_{S}^{0}", "#Lambda", "#bar{#Lambda}", "#Xi^{-}", "#Xi^{+}", "#Omega^{-}", "#Omega^{+}", "#pi^{+}+#pi^{-}"};
  TString multiplicityPave[] = {"MB", "0-5%", "5-10%", "10-20%", "20-30%", "30-40%", "40-50%", "50-70%", "70-100%"};
  TString dir = "/home/mima/下载/Macros/analysisresult";
  TString analysisfile = "/819482MCLHC26h3";
  TString suffix[] = {"", "_Anits1", "_notvx", "_norequireits", "_noft0vspv"};
  int whichSuffix = 0;
  TString analysisFilePath = dir + analysisfile;
  // TFile *fFile = new TFile(Form("%s/AnalysisResults.root",
  // analysisFilePath.Data()));
  TFile *fFile = new TFile(Form("%s/AnalysisResults.root", analysisFilePath.Data()));
  TFile *fFileeff = new TFile(Form("%s/eff/Eff_%s.root", analysisFilePath.Data(), name[part].Data()));
  // TFile *objfile = new TFile("/home/mima/下载/ff.root");
  // TList *list = (TList *)objfile->Get("ccdb_object");
  // TObject *obj = list->FindObject("hEfficiencyLambdaMultVsPhi");
  TCanvas *eff1D = new TCanvas("c", "", 2000, 1600);
  eff1D->Divide(2, 2);

  TH2F *EffHistetapt;
  TH2F *EffHistetaptclone;
  if (fFileeff && !fFileeff->IsZombie()) {
    THnF *effhist = (THnF *)fFileeff->Get(Form("hEfficiency%sMultVsPhi", name[part].Data()));
    if (effhist && !effhist->IsZombie()) {
      eff1D->cd(4);
      int mult = 1;
      effhist->GetAxis(3)->SetRangeUser(mult, mult);
      THnF *effhistclone = (THnF *)effhist->Clone();
      effhistclone->GetAxis(3)->SetRangeUser(8, 8);
      EffHistetapt = (TH2F *)effhist->Projection(0, 1);
      EffHistetaptclone = (TH2F *)effhistclone->Projection(0, 1);
      std::cout << "[Effplot2D] X 轴 = " << EffHistetapt->GetXaxis()->GetTitle()
                << " (" << EffHistetapt->GetNbinsX() << " bins), Y 轴 = "
                << EffHistetapt->GetYaxis()->GetTitle()
                << " (" << EffHistetapt->GetNbinsY() << " bins)" << std::endl;
      if (part == 0) {
        EffHistetapt->GetYaxis()->SetRangeUser(8, 15); // pT
        EffHistetapt->GetZaxis()->SetRangeUser(0.8, 1);
        EffHistetaptclone->GetYaxis()->SetRangeUser(8, 15); // pT
      } else {
        EffHistetapt->GetYaxis()->SetRangeUser(1, 8); // pT
        EffHistetaptclone->GetYaxis()->SetRangeUser(1, 8); // pT
      }
      EffHistetapt->GetXaxis()->SetRangeUser(-0.8, 0.8); // η 保持全范围
      EffHistetapt->GetXaxis()->SetTitle("#eta");
      EffHistetapt->GetYaxis()->SetTitle("p_{T} (GeV/c)");
      EffHistetapt->GetZaxis()->SetTitle("Efficiency");
      EffHistetapt->GetXaxis()->SetTitleOffset(1.4);
      EffHistetapt->GetYaxis()->SetTitleOffset(1.6);
      EffHistetapt->GetZaxis()->SetTitleOffset(1.4);
      EffHistetapt->SetName(Form("pt_eta_a_%d", mult));
      EffHistetapt->SetStats(0);
      EffHistetapt->SetTitle(Form("%s: Efficiency vs p_{T} and #eta (Cent %s)", finalNames[part].Data(), multiplicityPave[mult].Data()));
      EffHistetapt->Draw("surf1");
      Double_t bin[] = {11, 0.3, 3, 15};
      std::cout << "效率误差: " << effhist->GetBinError(effhist->GetBin(bin)) << std::endl;
      std::cout << "效率: " << effhist->GetBinContent(effhist->GetBin(bin)) << std::endl;
    }
  }
  TFile *fileNew = new TFile(Form("%s/eff/Eff_%s.root", analysisFilePath.Data(), name[part].Data()), "RECREATE");

  THnF *genHist = (THnF *)fFile->Get(Form("h-strange-correlation%s/GeneratedWithPV/h%s", suffix[whichSuffix].Data(), name[part].Data()));
  Plotter::SetFullRange(genHist);
  TH3F *genHist3D;
  std::vector<std::vector<double>> genBinEdges = GetBinEdgesFromTHn(genHist);
  std::cout << "到了" << std::endl;
  double phi[2] = {0.0, 7.0};
  double eta[2] = {-0.8, 0.8};
  std::vector<std::vector<double>> newBinEdges = {genBinEdges[0], genBinEdges[1], std::vector<double>(phi, phi + 2), genBinEdges[3]};

  Int_t nbins[4] = {(Int_t)(genBinEdges[0].size() - 1),
                    (Int_t)(genBinEdges[1].size() - 1), 1,
                    (Int_t)(genBinEdges[3].size() - 1)};
  THnF *newHistreco =
      new THnF("hEfficiencyNew", "Efficiency New", 4, nbins, newBinEdges);
  THnF *newHistgen =
      new THnF("hEfficiencyNew", "Efficiency New", 4, nbins, newBinEdges);
  if (part == 0) {
    genHist->GetAxis(0)->SetRangeUser(8, 15);
  } else {
    genHist->GetAxis(0)->SetRangeUser(1, 8);
  }
  std::cout << "末尾" << genBinEdges[0].back() << std::endl;
  if (genHist != nullptr) {
    genHist3D = (TH3F *)genHist->Projection(0, 1, 3);
    genHist->Sumw2();
  } else {
    std::cerr << "[ERROR] Failed to get genHist: "
                 "h-strange-correlation/GeneratedWithPV/h"
              << name[part].Data() << std::endl;
  }
  THnF *recoHist;
  TH3F *recoHist3D;
  if (part == 0) {
    recoHist = (THnF *)fFile->Get(
        Form("h-strange-correlation%s/hTriggerPrimaryEtaVsPt",
             suffix[whichSuffix].Data()));
  } else {
    recoHist =
        (THnF *)fFile->Get(Form("h-strange-correlation%s/h%sEtaVsPtVsPhiVsCent",
                                suffix[whichSuffix].Data(), name[part].Data()));
  }
  if (recoHist != nullptr) {
    recoHist->Sumw2();
    recoHist3D = (TH3F *)recoHist->Projection(0, 1, 3);
  } else {
    std::cerr << "[ERROR] Failed to get recoHist: h-strange-correlation/h"
              << name[part].Data() << "EtaVsPtVsPhiVsCent" << std::endl;
  }
  Plotter::SetFullRange(recoHist);
  Double_t nbin[] = {11, 0.3, 3, 15};
  cout << "重建" << recoHist->GetBinContent(recoHist->GetBin(nbin)) << std::endl;
  cout << "产生" << genHist->GetBinContent(genHist->GetBin(nbin)) << std::endl;

  if (part == 0) {
    recoHist->GetAxis(0)->SetRangeUser(8, 15);
  } else {
    recoHist->GetAxis(0)->SetRangeUser(1, 8);
  }

  THnF *recoHist_Bckg = nullptr;
  TH3F *recoHist_Bckg3D = nullptr;
  if (part > 0) {
    recoHist_Bckg = (THnF *)fFile->Get(
        Form("h-strange-correlation%s/h%sEtaVsPtVsPhiVsCentBg",
             suffix[whichSuffix].Data(), name[part].Data()));
    if (recoHist_Bckg != nullptr) {
      recoHist_Bckg->Sumw2();
      recoHist_Bckg3D = (TH3F *)recoHist_Bckg->Projection(0, 1, 3);
    } else {
      std::cerr
          << "[ERROR] Failed to get recoHist_Bckg: h-strange-correlation/h"
          << name[part].Data() << "EtaVsPtVsPhiVsCentBg" << std::endl;
    }
  }
  if (part != 0) {
    recoHist->Add(recoHist_Bckg, -1);
    recoHist3D->Add(recoHist_Bckg3D, -1);
  } else {
    // recoHist->GetAxis(0)->SetRangeUser(8, 50);
    // genHist->GetAxis(0)->SetRangeUser(8, 50);
    recoHist3D->GetXaxis()->SetRangeUser(8, 15);

    TH2F *recoHist2D = (TH2F *)recoHist3D->Project3D("yx");
    TH2F *genHist2D = (TH2F *)genHist3D->Project3D("yx");
  }
  // genHist3D实际是TH3D类型，Clone()会保留TH3D，
  // 改为由CloneHistWithContentAndError在内部新建真正的TH3F
  TH3F *genHist3DContent = nullptr;
  TH3F *genHist3DError = nullptr;
  CloneHistWithContentAndError(genHist3D, genHist3DContent, genHist3DError);
  genHist3DContent->SetName(Form("hEfficiency%sMult", name[part].Data()));
  genHist3DError->SetName(Form("hEfficiency%sMultError", name[part].Data()));
  genHist3D->SetName(Form("hEfficiency%sMultOrig", name[part].Data()));
  genHist3D->Write();
  genHist3DContent->Write();
  genHist3DError->Write();
  FillNewHistFromRecoByCenter(newHistreco, recoHist3D);
  FillNewHistFromRecoByCenter(newHistgen, genHist3D);
  newHistreco->Divide(newHistgen);
  newHistreco->SetName(Form("hEfficiency%sMultVsPhi", name[part].Data()));
  newHistreco->Write();
  eff1D->cd(3);
  TH1D *genHist3 = genHist->Projection(3);
  TH1D *recoHist3 = recoHist->Projection(3);
  recoHist3->Divide(genHist3);
  recoHist3->SetStats(0);
  recoHist3->SetTitle(Form("%s: Efficiency as a function of centrality", finalNames[part].Data()));
  recoHist3->GetXaxis()->SetTitle("Centrality (%)");
  recoHist3->SetName("eta_eff");
  recoHist3->SetName("mult_eff");
  recoHist3->Write();
  recoHist3->Draw("P E");

  // float le = 1;
  // float re = 50;
  // genHist->GetAxis(0)->SetRangeUser(le, re);
  // genHist->SetTitle(Form("K0s:%.0f<Pt<%.0f", le, re));
  TH1D *genHist1 = genHist->Projection(1);
  genHist1->SetName("eta_gen");
  genHist1->Write();
  // recoHist->GetAxis(0)->SetRangeUser(le, re);
  eff1D->cd(2);
  TH1D *recoHist1 = recoHist->Projection(1);
  recoHist1->SetName("eta_reco");
  recoHist1->Write();
  recoHist1->Divide(genHist1);
  recoHist1->SetTitle(Form("%s: Efficiency as a function of eta", finalNames[part].Data()));
  recoHist1->GetXaxis()->SetTitle("#eta");
  recoHist1->SetStats(0);
  recoHist1->SetName("eta_eff");
  recoHist1->Write();
  recoHist1->Draw("P E");

  eff1D->cd(1);
  TH1D *genHist0 = genHist->Projection(0);
  TH1D *recoHist0 = recoHist->Projection(0);
  recoHist0->Divide(genHist0);
  recoHist0->SetStats(0);
  recoHist0->SetTitle(Form("%s: Efficiency as a function of P_{T}", finalNames[part].Data()));
  recoHist0->GetXaxis()->SetTitle("P_{T} (GeV/c)");
  recoHist0->SetName("pt_eff");
  recoHist0->Write();
  recoHist0->Draw("P E");
  eff1D->SaveAs(Form("%s/eff/Effplot_%s.png", analysisFilePath.Data(),
                     name[part].Data()));
  delete eff1D;
  float m = 1;
  genHist->GetAxis(3)->SetRangeUser(m, 99 * m);
  recoHist->GetAxis(3)->SetRangeUser(m, 99 * m);
  TH2D *genHist01 = genHist->Projection(0, 1);
  genHist01->SetName("pt_eta_gen");
  TH2D *recoHist01 = recoHist->Projection(0, 1);
  recoHist01->SetName("pt_eta_reco");

  if (recoHist != nullptr) {
    EffHistetaptclone->Write();
    EffHistetapt->Write();
    genHist01->Write();
    recoHist01->Write();
    recoHist01->Divide(genHist01);
    recoHist01->SetStats(0);
    recoHist01->SetTitle("Efficiency as a function of P_{T},eta");
    recoHist01->SetName(Form("pt_eta_b_eff_%f", m));
    recoHist01->Write();
  } else {
    std::cerr << "[WARNING] recoHist is null, skip writing to file."
              << std::endl;
  }
  fileNew->Close();
}