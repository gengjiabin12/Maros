void comparemass()
{
  TString filepath = "/home/mima/下载/Macros/analysisresult/";
  TString MCpbpb = "708162pbpb25anpass1idclassical";
  TString datapbpb = "693769Cpbpbv0all";
  TString rootfile = "tuple_apass5k0s.root";
  TFile *MCpbpbf = new TFile(Form("%s%s/%s", filepath.Data(), MCpbpb.Data(), rootfile.Data()));
  TFile *datapbpbf = new TFile(Form("%s%s/%s", filepath.Data(), datapbpb.Data(), rootfile.Data()));
  TH1D *MCmassWidth = (TH1D *)MCpbpbf->Get("hLambdaWidth");
  TH1D *datapbmassWidth = (TH1D *)datapbpbf->Get("hLambdaWidth");
  TH1D *MCmassMean = (TH1D *)MCpbpbf->Get("hLambdaMean");
  TH1D *datapbmassMean = (TH1D *)datapbpbf->Get("hLambdaMean");
  TCanvas *c1 = new TCanvas("c1", "Mass Comparison", 1600, 600);
  c1->Divide(2, 1);
  c1->cd(1);
  MCmassMean->SetLineColor(kRed);
  datapbmassMean->SetLineColor(kBlue);
  MCmassMean->GetXaxis()->SetRangeUser(1, 8);
  MCmassMean->GetYaxis()->SetRangeUser(0.9 * datapbmassMean->GetMinimum(), 1.1 * MCmassMean->GetMaximum());
  std::cout << "MC mass mean: " << MCmassMean->GetMaximum() << std::endl;
  MCmassMean->Draw();
  datapbmassMean->Draw("SAME");

  c1->cd(2);
  MCmassWidth->SetLineColor(kRed);
  datapbmassWidth->SetLineColor(kBlue);
  MCmassWidth->GetXaxis()->SetRangeUser(1, 8);
  // MCmassWidth->GetYaxis()->SetRangeUser(0.94 * MCmassWidth->GetMinimum(), 1.05 * datapbmassWidth->GetMaximum());
  MCmassWidth->Draw();
  datapbmassWidth->Draw("SAME");

  c1->SaveAs(Form("%s%s/Plots/Fits/k0smass/mass_comparison.png", filepath.Data(), MCpbpb.Data()));
}
