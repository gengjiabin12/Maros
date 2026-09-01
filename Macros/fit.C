#include <Riostream.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TF1.h>
#include <TAttFill.h>
#include <TFile.h>
#include <TCanvas.h>
#include <TString.h>
#include "Plotter.h"


Double_t BackgroundFunc1(const Double_t* x, const Double_t* par) {
    Double_t xVal = x[0];

    if (xVal > par[3] && xVal < par[4]) {
        TF1::RejectPoint();
        return 0;
    }
    return par[0] + par[1] * xVal + par[2] * xVal * xVal;
}
    
Double_t BackgroundFunc2(const Double_t* x, const Double_t* par)
{
    Double_t xVal = x[0];
    if ( xVal < 0.51) {
        TF1::RejectPoint();
        return 0;
    }
    Double_t background = par[0] + par[1] * xVal + par[2]*xVal*xVal;
  //  Double_t background = par[0];
    return background;
}


void fit(){

    string dir = "/Users/cuikai/Downloads/";
    string name = "AnalysisResults-2.root";
    //string name = "AnalysisResults.root";
    string filename = dir + name;
    
    TString histinput[7] = {"h3dMassK0Short","h3dMassLambda","h3dMassAntiLambda","h3dMassXiMinus","h3dMassXiPlus","h3dMassOmegaMinus","h3dMassOmegaPlus"};
    TString histoutput[7] = {"histMassK0Short_","histMassLambda_","histMassAntiLambda_","histMassXiMinus_","histMassXiPlus_","histMassOmegaMinus_","histMassOmegaPlus_"};
    TString meanName[7] = {"K0Short_mean","Lambda_mean","AntiLambda_mean","XiMinus_mean","XiPlus_mean","OmegaMinus_mean","OmegaPlus_mean"};
    TString widthName[7] = {"K0Short_width","Lambda_width","AntiLambda_width","XiMinus_width","XiPlus_width","OmegaMinus_width","OmegaPlus_width"};
    TString Name[7] = {"K0Short","Lambda","AntiLambda","XiMinus","XiPlus","OmegaMinus","OmegaPlus"};
    double parameter0[7]={3e+04,-7e+05,1e+05,-3e+04,-3e+04,1e+03,1e+03};
    double parameter1[7]={0,};
    double parameter3[7]={0,};
    double parameter4[7]={0.498,1.115,1.115,1.321,1.321,1.672,1.672};
    double parameter5[7]={0.001,0.003,0.003,0.004,0.004,0.01,0.01};
    double parameterwidth0[7]={0.00294454,-0.129237,0.00127,0.0016,0.0019,0.00188,0.00185};
    double parameterwidth1[7]={0.000801879,0.0000941865,0.000172,0.000286,0.00022,0.00032,0.00033};
    double parameterwidth2[7]={0.00490991,0.001461,0.00261,0.00392,0.0037,0.0060,0.0055};
    double parameterwidth3[7]={1.,0.0687226,2.02,1.56,1.63,1.77,1.51};
    double parametermean0[7]={0.495,1.114,1.114,1.32095,1.32095,1.67197,1.67177};
    double parametermean1[7]={0.000160,0.000314,0.000314,0.00006717,0.00006717,0.00,0.0000586867};
    double parametermean2[7]={-0.03,0.140,0.140,-0.00169506,-0.00169506,-0.01296,-0.0135192};
    double parametermean3[7]={3.06,11.9,11.9,1.28465,1.28465,1.89985,2.04057};
    double bin1[7]={0.4,1.07,1.07,1.25,1.25,1.6,1.6};
    double bin2[7]={0.47,1.10,1.101,1.30,1.30,1.651,1.651};
    double bin3[7]={0.52,1.135,1.135,1.34,1.34,1.69,1.69};
    double bin4[7]={0.56,1.25,1.25,1.42,1.77,1.77};
    double peakPosition[7][20]={0,};
    double peakWidth[7][20]={0,};
    double uncertaintyMean[7][20]={0,};
    double uncertaintyWidth[7][20]={0,};
    double par0,par1,par2,par3=0;
    const Int_t nPtBins = 9;
    Double_t ptBins[nPtBins+1]={0.,1.,2.,3.,4.,6.,8.,10.,12.,15.};
    Int_t ptBinsInt[nPtBins+1]={0,1,2,3,4,6,8,10,12,15};
    TString ptBinRange[9] = {"0-1","1-2","2-3","3-4","4-6","6-8","8-10","10-12","12-15"};
    //get the inputhists from the .root file.
    TFile *f = new TFile( filename.c_str() );
    TDirectoryFile *my_dir = (TDirectoryFile*)f->Get("hstrangecorrelationfilter");

    //set some fit cunction: liner to background and liner + gaus to signal
    //TF1 *fullfit = new TF1( "fullfit", "[0]+[1]*x+[2]*x*x+[3]*TMath::Gaus(x,[4],[5])", 0.47, 0.53);
    TF1 *fullfit = new TF1( "fullfit", "[0]+[1]*x+[2]*x*x+[3]*TMath::Gaus(x,[4],[5])", 1.10, 1.13);
    TF1 *bgright = new TF1( "bgright", "[0]+[1]*x", 0.4, 0.6);
    //TF1 *bgleft = new TF1( "bgleft", BackgroundFunc1, 0.4, 0.47, 3);
    //TF1 *signal = new TF1( "signal", "gaus", 0.4, 0.6);
    
    //create a .root file to save the outputhists.
    TFile *file_Tuple = new TFile ("tuple_apass4Lam.root","recreate");
    //for (int i=0; i<1; i++){
    for (int i=1; i<2; i++){

        Double_t range[2]={bin2[i],bin3[i]};
        TH3F *inputhist = (TH3F*)my_dir->Get( histinput[i] );
        TCanvas *c = new TCanvas();
  
        for (int j=0; j<nPtBins; j++){
            
            TString histnum=histoutput[i]+(j+1);
            
            TH1D *histout = new TH1D(histnum, "", 100,5000,5400);
            //slice the 2D hists to 1D hist.
            int binleft = inputhist->GetXaxis()->FindBin(ptBins[j]+1e-6);
            int binright = inputhist->GetXaxis()->FindBin(ptBins[j+1]+1-1e-6);
            inputhist->ProjectionY(histnum,binleft,binright);
            histout->SetTitle(Form("histMass%s_Pt%d-%dGev/c",Name[i].Data(),ptBinsInt[j],ptBinsInt[j+1]));
            histout->GetYaxis()->SetTitle("Entry");
            //histout->GetXaxis()->SetRangeUser(0.44,0.56);
            histout->GetXaxis()->SetRangeUser(1.09,1.14);
            //TF1 *bgleft = new TF1( "bgleft", BackgroundFunc1, 0.44, 0.56, 5);
            TF1 *bgleft = new TF1( "bgleft", BackgroundFunc1, 1.09, 1.14, 5);
            bgleft->SetParameter(0, histout->GetMaximum());
            bgleft->SetParameter(1, 0);
            bgleft->SetParameter(2, 1);
            //bgleft->SetParameter(3, 0.48-0.002*j);
            //bgleft->SetParameter(4, 0.53+0.003*j);
            bgleft->SetParameter(3, 1.102-0.001*j);
            bgleft->SetParameter(4, 1.125+0.001*j);
            double numEvents = histout->GetEntries();
            if (numEvents < 500) continue;
            //do fit
            histout->Fit(bgleft,"RNL");
            bgleft->SetParameter(0, bgleft->GetParameter(0));
            bgleft->SetParameter(1, bgleft->GetParameter(1));
            bgleft->SetParameter(2, bgleft->GetParameter(2));
            bgleft->SetParameter(3, bgleft->GetParameter(3));
            bgleft->SetParameter(4, bgleft->GetParameter(4));
            histout->Fit(bgleft,"RNL+");
            //set some config parameters.
            par0 = bgleft->GetParameter(0);
            par1 = bgleft->GetParameter(1);
            par2 = bgleft->GetParameter(2);
            bgleft->SetLineColor(kBlue);
            //bgleft->Draw("");
            
            fullfit->FixParameter(0,par0);
            fullfit->FixParameter(1,par1);
            fullfit->FixParameter(2,par2);
            fullfit->SetParameter(3,0.4*histout->GetBinContent(histout->FindBin(parameter4[i])));
            fullfit->SetParameter(4,parameter4[i]);
            fullfit->SetParameter(5,parameter5[i]);

            //fullfit->SetParLimits(3, 0, histout->GetBinContent(histout->FindBin(parameter4[i])));
            //fullfit->SetParLimits(4, 0.44,0.56);
            //fullfit->SetParLimits(5, 0.001, 0.012);
              
            //histout->Fit(fullfit,"","",0.48-0.002*j,0.53+0.003*j);
            histout->Fit(fullfit,"","",1.102-0.001*j,1.125+0.001*j);
            //histout->Fit("fullfit","","",bin2[i]-0.003*j,bin3[i]+0.003*j);
            fullfit->SetParameter(3, fullfit->GetParameter(3));
            fullfit->SetParameter(4, fullfit->GetParameter(4));
            fullfit->SetParameter(5, fullfit->GetParameter(5));
            //histout->Fit(fullfit,"","",0.48-0.002*j,0.53+0.003*j);
            histout->Fit(fullfit,"","",1.102-0.001*j,1.125+0.001*j);
            fullfit->Draw("same");
            TPaveText *pave = new TPaveText();
            Plotter::SetPaveText(pave,42,0.04, 0, 0,15,0,0.15,0.35,0.65,0.80);
            pave->SetTextSize(0.04);
            //pave->AddText("K_{S}^{0}");
            pave->AddText("Lambda");
            pave->AddText(Form("Pt: %s GeV/c",ptBinRange[j].Data())); 
            pave->Draw("same");

            //TF1*funBack = new TF1("Back","[0]+[1]*x+[2]*x*x",0.44, 0.56);
            TF1*funBack = new TF1("Back","[0]+[1]*x+[2]*x*x",1.09, 1.16);
            for(int k=0; k<3;k++){
            funBack->SetParameter(k,fullfit->GetParameter(k));
            }
            funBack->SetLineWidth(4);
            funBack->SetLineColor(kViolet+1);
            funBack->SetLineStyle(2);
            funBack->Draw("same");  
            //TF1*fun2Gaus = new TF1("2gaus", "gaus(0)",0.44, 0.56);
            TF1*fun2Gaus = new TF1("2gaus", "gaus(0)",1.09, 1.16);
            for(int k=0; k<3;k++){
            fun2Gaus->SetParameter(k,fullfit->GetParameter(i+3));
            }
            fun2Gaus->SetLineWidth(4);
            fun2Gaus->SetLineColor(kPink+8);
            fun2Gaus->SetLineStyle(2);
            //fun2Gaus->Draw("same");
            //save the parameters we get from the fit before.
            peakPosition[i][j]=fullfit->GetParameter(4);
            uncertaintyMean[i][j]=fullfit->GetParError(4);
            peakWidth[i][j]= abs(fullfit->GetParameter(5));
            uncertaintyWidth[i][j]=fullfit->GetParError(5);
            
            c->Write(histnum);
            TString outputfilename = TString::Format("~/Desktop/FitPlots/%s%d.pdf", histoutput[i].Data(),j);
            c->SaveAs(outputfilename);
        }
    }
    //set two fit function.
    TF1 *meanfitK0 = new TF1( "meanfitK0", "[0]+[1]*x", 0, 10);
    TF1 *widthfitK0 = new TF1( "widthfitK0", "[0]+[1]*x", 0, 10);
    TF1 *widthfit = new TF1( "widthfit", "[0]+[1]*x+[2]*TMath::Exp(-[3]*x)", 0, 10);
    TF1 *meanfit = new TF1( "meanfit", "[0]+[1]*x+[2]*TMath::Exp(-[3]*x)", 0, 10);
    TF1 *meanfitnew = new TF1( "meanfitnew", "[0]+[1]*x", 1, 10);
    double x[20],y[20],z[20],errors[20]={0};
    
   //for(int k =0; k<1; k++){
for(int k =1; k<2; k++){

        for(int l=0; l<9; l++){
            x[l]=peakPosition[k][l];
            y[l]=peakWidth[k][l];
            errors[l]=uncertaintyWidth[k][l];
            z[l]=l+1;
        }
        
        TCanvas *c = new TCanvas("c","",900,530);
        TH1D * gr2 = new TH1D("Width","",nPtBins,ptBins);
        widthfit->SetParameters(parameterwidth0[k], parameterwidth1[k], parameterwidth2[k], parameterwidth3[k]);
        
        for (int num2 = 0; num2 < 9; num2++)
        {
            gr2->SetBinContent(num2+1, y[num2]);
            gr2->SetBinError(num2+1, errors[num2]);
        }
        //gr2->SetMarkerColor(4);
        gr2->SetMarkerStyle(20);
        gr2->SetTitle(widthName[k]);

        //gr2->SetLineColor(0);
        //gr2->RemovePoint(0);

        gr2->GetXaxis()->SetTitle("#it{p}_{T} (GeV/c)");
        gr2->GetYaxis()->SetTitle("Width");
        if (k == 0) gr2->Fit("widthfit","w","",0,15);
        if (k == 0) gr2->Fit("widthfit","w","",0,15);
        if (k == 0) gr2->Fit("widthfit","w","",0,15);
        else {
            gr2->Fit("widthfit","w","",0,15);
            gr2->Fit("widthfit","w","",0,15);
            gr2->Fit("widthfit","w","",0,15);
            //gr2->Fit("widthfit1","","",0,15);
        }
        gr2->SetStats(kFALSE);
        gr2->Draw();
        TPaveText *pave = new TPaveText();
        Plotter::SetPaveText(pave,42,0.04, 0, 0,15,0,0.15,0.35,0.65,0.80);
        pave->SetTextSize(0.04);
        //pave->AddText("K_{S}^{0}");
        pave->AddText(Form("par0: %f +/- %f ",widthfit->GetParameter(0),widthfit->GetParError(0))); 
        pave->AddText(Form("par1: %f +/- %f ",widthfit->GetParameter(1),widthfit->GetParError(1))); 
        pave->AddText(Form("par2: %f +/- %f ",widthfit->GetParameter(2),widthfit->GetParError(2))); 
        pave->AddText(Form("par3: %f +/- %f ",widthfit->GetParameter(3),widthfit->GetParError(3))); 
        pave->Draw("same");
        gr2->Write();
        c->Write(widthName[k]);

        c->SaveAs(Form("~/Desktop/%sWidth_apass4.pdf",Name[k].Data()));    
    }
    
   //for(int k =0; k<1; k++){
    for(int k =1; k<2; k++){

        for(int l=0; l<9; l++){
            x[l]=peakPosition[k][l];
            y[l]=peakWidth[k][l];
            errors[l]=uncertaintyMean[k][l];
            z[l]=l+1;
        }
        
        TCanvas *c = new TCanvas("c","",900,530);
        TH1D * gr = new TH1D("Mean","",nPtBins,ptBins);
        meanfit->SetParameters(parametermean0[k], parametermean1[k], parametermean2[k], parametermean3[k]);
        //meanfit->SetParLimits(1,0,1);
        for (int num = 0; num < 9; num++)
        {
            gr->SetBinContent(num+1, x[num]);
            gr->SetBinError(num+1, errors[num]);
        }
        //gr2->SetMarkerColor(4);
        gr->SetMarkerStyle(20);
        gr->SetTitle(meanName[k]);
        //gr2->SetLineColor(0);
        //gr->RemovePoint(0);

        gr->GetXaxis()->SetTitle("#it{p}_{T} (GeV/c)");
        gr->GetYaxis()->SetTitle("Mean(GeV/c^{2})");
        if (k == 3 | k == 4)
            {
              gr->SetMinimum(1.318);
              gr->SetMaximum(1.324);
            }

        if(k == 0)  gr->Fit("meanfitK0","w","",0,15);
        if(k == 0)  gr->Fit("meanfitK0","w","",0,15);
        if(k == 0)  gr->Fit("meanfitK0","w","",0,15);
        else {
            gr->Fit("meanfitK0","","",0,15);
            gr->Fit("meanfitK0","","",0,15);
            gr->Fit("meanfitK0","","",0,15);
            //gr->Fit("meanfitnew","","",1,9);
        }
        TF1*funBack = new TF1("Back","[0]",0, 15);
            for(int k=0; k<1;k++){
            //funBack->SetParameter(k,1.115683);
            funBack->SetParameter(k,0.497611);
            }
            funBack->SetLineWidth(4);
            funBack->SetLineColor(kViolet+1);
            funBack->SetLineStyle(2);
            funBack->Draw("same"); 
        gr->SetStats(kFALSE);
        //gr->Draw();
        //Plotter::DrawUnity(kBlack,0.497,0,15);
        
        
        TPaveText *pave = new TPaveText();
        Plotter::SetPaveText(pave,42,0.04, 0, 0,15,0,0.15,0.35,0.55,0.85);
        pave->SetTextSize(0.04);
        //pave->AddText("K_{S}^{0}");
        pave->AddText("");
        pave->AddText(Form("par0: %f +/- %f ",meanfitK0->GetParameter(0),meanfitK0->GetParError(0))); 
        pave->AddText(Form("par1: %f +/- %f ",meanfitK0->GetParameter(1),meanfitK0->GetParError(1)));
        //pave->AddText(Form("par2: %f +/- %f ",meanfit->GetParameter(2),meanfit->GetParError(2)));
        //pave->AddText(Form("par3: %f +/- %f ",meanfit->GetParameter(3),meanfit->GetParError(3)));
        pave->Draw("same");
        gr->Write();
    
        c->Write(meanName[k]);
        c->SaveAs(Form("~/Desktop/%sMean_apass4.pdf",Name[k].Data()));  
    }
    
  file_Tuple->Close();
  
  }
