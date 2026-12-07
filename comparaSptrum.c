void SetFullRange(THnF *hist) {
  if (!hist)
    return;

  Int_t nDims = hist->GetNdimensions();
  for (Int_t ndim = 0; ndim < nDims; ndim++) {
    TAxis *axis = hist->GetAxis(ndim);
    if (axis) {
      axis->SetRange(1, axis->GetNbins());
    }
  }
}
void comparaSptrum() {
  TFile *fl = new TFile("/home/mima/下载/Macros/analysisresult/688340MCf3gp/AnalysisResults.root");
  TFile *fm = new TFile("/home/mima/下载/Macros/analysisresult/677335MCf3gp/AnalysisResults.root");
  THnF *hEfficiencyK0Shortl = (THnF *)fl->Get("h-strange-correlation/hK0ShortEtaVsPtVsPhiVsCent");
  THnF *hEfficiencyK0Shortm = (THnF *)fm->Get("h-strange-correlation/hK0ShortEtaVsPtVsPhiVsCent");
  THnF *hEfficiencyK0Shortl_gen = (THnF *)fl->Get("h-strange-correlation/GeneratedWithPV/hK0Short");
  THnF *hEfficiencyK0Shortm_gen = (THnF *)fm->Get("h-strange-correlation/GeneratedWithPV/hK0Short");
  THnF *hEfficiencyK0Shortlbg = (THnF *)fl->Get("h-strange-correlation/hK0ShortEtaVsPtVsPhiVsCentBg");
  THnF *hEfficiencyK0Shortmbg = (THnF *)fm->Get("h-strange-correlation/hK0ShortEtaVsPtVsPhiVsCentBg");
  hEfficiencyK0Shortl->Add(hEfficiencyK0Shortlbg, -1);
  hEfficiencyK0Shortm->Add(hEfficiencyK0Shortmbg, -1);
  SetFullRange(hEfficiencyK0Shortl);
  SetFullRange(hEfficiencyK0Shortm);
  SetFullRange(hEfficiencyK0Shortl_gen);
  SetFullRange(hEfficiencyK0Shortm_gen);
  TH1F *hEfficiencyK0Shortlpt = (TH1F *)hEfficiencyK0Shortl->Projection(0);
  TH1F *hEfficiencyK0Shortmpt = (TH1F *)hEfficiencyK0Shortm->Projection(0);
  TH1F *hEfficiencyK0Shortlpt_gen = (TH1F *)hEfficiencyK0Shortl_gen->Projection(0);
  TH1F *hEfficiencyK0Shortmpt_gen = (TH1F *)hEfficiencyK0Shortm_gen->Projection(0);
  // 更精致的版本
  TCanvas *c1 = new TCanvas("c1", "", 800, 850);

  // 定义pad位置
  TPad *pad1 = new TPad("pad1", "pad1", 0.01, 0.30, 0.99, 0.99);
  pad1->SetBottomMargin(0.02);
  pad1->SetLeftMargin(0.15);
  pad1->Draw();
  pad1->cd();

  hEfficiencyK0Shortmpt->SetMarkerStyle(20);
  hEfficiencyK0Shortmpt->SetMarkerColor(kBlue);
  hEfficiencyK0Shortlpt->SetMarkerStyle(20);
  hEfficiencyK0Shortlpt->SetMarkerColor(kRed);

  hEfficiencyK0Shortlpt->SetTitle("K0Short pT spectrum");
  hEfficiencyK0Shortlpt->GetXaxis()->SetTitle("pT (GeV/c)");
  hEfficiencyK0Shortlpt->GetYaxis()->SetTitle("Counts");
  hEfficiencyK0Shortmpt->GetXaxis()->SetRangeUser(1, 8);

  hEfficiencyK0Shortmpt->Draw("pe");
  hEfficiencyK0Shortlpt->Draw("pesame");

  TLegend *leg1 = new TLegend(0.65, 0.75, 0.88, 0.88);
  leg1->SetBorderSize(0);
  leg1->AddEntry(hEfficiencyK0Shortmpt, "mpt", "p");
  leg1->AddEntry(hEfficiencyK0Shortlpt, "lpt", "p");
  leg1->Draw();

  // 下面的pad
  c1->cd();
  TPad *pad2 = new TPad("pad2", "pad2", 0.01, 0.01, 0.99, 0.30);
  pad2->SetTopMargin(0.);
  pad2->SetLeftMargin(0.15);
  pad2->SetBottomMargin(0.15);
  pad2->Draw();
  pad2->cd();

  TH1F *hRatio = (TH1F *)hEfficiencyK0Shortmpt->Clone("hRatio");
  hRatio->Divide(hEfficiencyK0Shortlpt);
  hRatio->SetMarkerStyle(20);
  hRatio->SetMarkerColor(kBlack);
  hRatio->SetTitle("");

  hRatio->GetXaxis()->SetTitle("pT (GeV/c)");
  hRatio->GetYaxis()->SetTitle("mpt/lpt");
  hRatio->GetXaxis()->SetRangeUser(1, 8);
  hRatio->GetXaxis()->SetLabelSize(0.08);
  hRatio->GetXaxis()->SetTitleSize(0.08);
  hRatio->GetYaxis()->SetLabelSize(0.08);
  hRatio->GetYaxis()->SetTitleSize(0.08);

  hRatio->Draw("pe");

  c1->SaveAs("/home/mima/下载/Macros/analysisresult/688340MCf3gp/K0Shortpt.png");
  delete c1;
  TCanvas *c2 = new TCanvas("c2", "", 800, 850);

  // 创建两个pad，调整位置和大小
  TPad *pad3 = new TPad("pad3", "pad3", 0.01, 0.30, 0.99, 0.99);
  TPad *pad4 = new TPad("pad4", "pad4", 0.01, 0.01, 0.99, 0.30);

  // 上pad设置
  pad3->SetBottomMargin(0.02);
  pad3->SetLeftMargin(0.15);
  pad3->SetRightMargin(0.05);
  pad3->SetTopMargin(0.05);
  pad3->Draw();
  pad3->cd();

  // 设置直方图样式
  hEfficiencyK0Shortmpt_gen->SetMarkerStyle(20);
  hEfficiencyK0Shortmpt_gen->SetMarkerSize(1.2);
  hEfficiencyK0Shortmpt_gen->SetMarkerColor(kBlue);
  hEfficiencyK0Shortmpt_gen->SetLineColor(kBlue);
  hEfficiencyK0Shortmpt_gen->SetTitle("");
  hEfficiencyK0Shortmpt_gen->GetXaxis()->SetTitle("p_{T} (GeV/c)");
  hEfficiencyK0Shortmpt_gen->GetYaxis()->SetTitle("Counts");
  hEfficiencyK0Shortmpt_gen->GetXaxis()->SetRangeUser(1, 8);
  hEfficiencyK0Shortmpt_gen->GetXaxis()->SetLabelSize(0.045);
  hEfficiencyK0Shortmpt_gen->GetXaxis()->SetTitleSize(0.05);
  hEfficiencyK0Shortmpt_gen->GetYaxis()->SetLabelSize(0.045);
  hEfficiencyK0Shortmpt_gen->GetYaxis()->SetTitleSize(0.05);
  hEfficiencyK0Shortmpt_gen->GetYaxis()->SetTitleOffset(1.2);

  hEfficiencyK0Shortmpt_gen->Draw("pe");

  hEfficiencyK0Shortlpt_gen->SetMarkerStyle(21);
  hEfficiencyK0Shortlpt_gen->SetMarkerSize(1.2);
  hEfficiencyK0Shortlpt_gen->SetMarkerColor(kRed);
  hEfficiencyK0Shortlpt_gen->SetLineColor(kRed);
  hEfficiencyK0Shortlpt_gen->Draw("pesame");

  // 图例
  TLegend *leg2 = new TLegend(0.65, 0.75, 0.88, 0.88);
  leg2->SetBorderSize(0);
  leg2->SetFillStyle(0);
  leg2->SetTextSize(0.04);
  leg2->AddEntry(hEfficiencyK0Shortmpt_gen, "mpt", "p");
  leg2->AddEntry(hEfficiencyK0Shortlpt_gen, "lpt", "p");
  leg2->Draw();

  // 下pad设置
  c2->cd();
  pad4->SetTopMargin(0.02);
  pad4->SetLeftMargin(0.15);
  pad4->SetRightMargin(0.05);
  pad4->SetBottomMargin(0.15);
  pad4->Draw();
  pad4->cd();

  // 计算比值
  TH1F *hRatiogen = (TH1F *)hEfficiencyK0Shortmpt_gen->Clone("hRatiogen");
  hRatiogen->Divide(hEfficiencyK0Shortlpt_gen);
  hRatiogen->SetMarkerStyle(20);
  hRatiogen->SetMarkerSize(1.0);
  hRatiogen->SetMarkerColor(kBlack);
  hRatiogen->SetLineColor(kBlack);
  hRatiogen->SetTitle("");
  hRatiogen->GetXaxis()->SetTitle("p_{T} (GeV/c)");
  hRatiogen->GetYaxis()->SetTitle("mpt / lpt");
  hRatiogen->GetXaxis()->SetRangeUser(1, 8);
  hRatiogen->GetXaxis()->SetLabelSize(0.08);
  hRatiogen->GetXaxis()->SetTitleSize(0.08);
  hRatiogen->GetXaxis()->SetTitleOffset(0.9);
  hRatiogen->GetYaxis()->SetLabelSize(0.08);
  hRatiogen->GetYaxis()->SetTitleSize(0.08);
  hRatiogen->GetYaxis()->SetTitleOffset(0.7);
  hRatiogen->GetYaxis()->SetNdivisions(505);

  // 根据比值范围自动调整Y轴
  Double_t maxRatio = hRatiogen->GetMaximum();
  Double_t minRatio = hRatiogen->GetMinimum();
  Double_t range = (maxRatio - minRatio) * 0.2;
  if (minRatio - range > 0.5) {
    hRatiogen->GetYaxis()->SetRangeUser(minRatio - range, maxRatio + range);
  } else {
    hRatiogen->GetYaxis()->SetRangeUser(0.5, 1.5);
  }

  hRatiogen->Draw("pe");

  // 画参考线 y=1
  TLine *line = new TLine(1, 1, 8, 1);
  line->SetLineColor(kGray + 2);
  line->SetLineStyle(2);
  line->SetLineWidth(2);
  line->Draw("same");

  // 在比值图上添加"Ratio"标签
  TLatex *lat = new TLatex();
  lat->SetTextSize(0.06);
  lat->SetTextColor(kGray + 2);
  lat->DrawLatex(7.3, 1.05, "Ratio = 1");

  c2->SaveAs("/home/mima/下载/Macros/analysisresult/688340MCf3gp/K0Shortpt_gen.png");
}