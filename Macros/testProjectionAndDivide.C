void testProjectionAndDivide() {
  /*
  TFile *file = new TFile("../data/AnalysisResults_Default_Expanded.root", "READ");
  
  THnF *hNd = (THnF*) file->Get("Same_K0Short_Signal_Expanded");
  hNd->Sumw2();
  //hNd->GetAxis(1)->SetRange(10,50);
  hNd->GetAxis(2)->SetRange(2,2);
  hNd->GetAxis(3)->SetRange(3,3);
  //hNd->GetAxis(4)->SetRange(2,2);
  //hNd->GetAxis(5)->SetRange(1,1);

  THnF *hNd2 = (THnF*) file->Get("Mixed_K0Short_Signal_Expanded");
  hNd2->Sumw2();
  //hNd->GetAxis(1)->SetRange(10,50);
  hNd2->GetAxis(2)->SetRange(2,2);
  hNd2->GetAxis(3)->SetRange(3,3);
  //hNd2->GetAxis(4)->SetRange(2,2);
  //hNd2->GetAxis(5)->SetRange(1,1);

  TH2F *fHist = (TH2F*) hNd ->Projection(0,1);
  TH2F *fHist2 = (TH2F*) hNd2 ->Projection(0,1);
  fHist->Divide(fHist2);
  TH1F *fHist3 = (TH1F*) fHist ->ProjectionX();
  for (int i = 0; i< fHist->GetXaxis()->GetNbins();i++){
    double content = fHist->GetBinContent(i+1);
    double error = fHist->GetBinError(i+1);
    //cout<<error<<endl;
  }
  
  fHist3->Draw("E");
  */
/*
TFile *file = new TFile("../data/AnalysisResults.root", "READ");
TH3F *hNd = (TH3F*) file->Get("h-strange-correlation/hK0ShortEtaVsPtVsPhi");
//TH1F* h = (TH1F*)hNd->ProjectionX();
TH1F* h = new TH1F("h", "", 10, 0, 10);
for (int i = 0; i< 10;i++){
  h->SetBinContent(i+1,hNd->GetBinContent(i+20,15,10));
  h->SetBinError(i+1,hNd->GetBinError(i+20,15,10));
}
//h->SetBinContent(1, 100);
//h->SetBinError(1, 3);
for (int i = 0; i< 10;i++){
  cout<<h->GetBinContent(i+1)<<endl;
}
h->Draw("E");
*/
/*
TFile *file = new TFile("../data/AnalysisResults_Default_Expanded.root", "READ");
TFile *file1 = new TFile("../data/AnalysisResults_Default_Expanded1.root", "READ");
  
THnF *hNd = (THnF*) file->Get("Same_K0Short_Signal_Expanded");
hNd->Sumw2();
hNd->GetAxis(2)->SetRange(2,2);
hNd->GetAxis(3)->SetRange(3,3);
//hNd->GetAxis(4)->SetRange(2,2);
//hNd->GetAxis(5)->SetRange(1,1);

THnF *hNd1 = (THnF*) file1->Get("Same_K0Short_Signal_Expanded");
hNd1->Sumw2();
hNd1->GetAxis(2)->SetRange(2,2);
hNd1->GetAxis(3)->SetRange(3,3);
//hNd->GetAxis(4)->SetRange(2,2);
//hNd->GetAxis(5)->SetRange(1,1);



TH2F *fHist = (TH2F*) hNd ->Projection(0);
TH2F *fHist2 = (TH2F*) hNd1 ->Projection(0);

for (int i = 0; i< fHist->GetXaxis()->GetNbins();i++){
  
  double error = fHist->GetBinError(i+1);
  double error2 = fHist2->GetBinError(i+1);
  cout<<error<<"  "<<error2<<endl;
}
*/
TCanvas *c = new TCanvas("x", "x", 800, 800);
gPad->SetLogy();
TFile *file = new TFile("/Users/cuikai/Desktop/h-Strangeness/data/Yields/K0s/YieldsWithSyst/YieldsWithSyst_K0s_MB_ptTrigg0.root", "READ");
TH1F *fHist = (TH1F*) file ->Get("fYieldWithSyst_UE_MB_pttrigger0");
fHist->Draw("E");
}