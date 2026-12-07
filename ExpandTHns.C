#include "Expander.C"

void ExpandTHns(TString address="../data/AnalysisResults_24pprefLam.root"){

  TFile *file = new TFile(address, "READ");
  TString variationTypes[]={"Default","K0Loose","K0Tight","MassTight","MassLoose","PVAcceptanceTight","TPCcrossedRowsTriggerTight","TPCcrossedRowsAssociatedTight", "TriggDCATight", "TPCPIDTight","TPCPIDLoose"};

  TString region[]={"Signal","RightBg","LeftBg"};
  TString particle[]={"AntiLambda" ,"Lambda"};
  //TString particle[]={"K0Short", "AntiLambda" ,"Lambda"};//,"Lambda","AntiLambda" "K0Short"};
  //TString particle[]={"XiMinus","XiPlus"};//,"OmegaMinus","OmegaPlus"
  // TString particle[]={"Pion"};

  Int_t nPart = sizeof(particle) / sizeof(TString);
  Int_t nReg = sizeof(region) / sizeof(TString);
  THnF *hNSameFull[3][3];
  TString histoName;
// 1
  TFile *fileNew = new TFile("../data/AnalysisResults_Default_Expanded.root", "RECREATE");

  for (size_t j = 0; j < nPart; j++) {
    for (size_t i = 0; i < nReg; i++) {
//2
      histoName = "h-strange-correlation/sameEvent/";
      //histoName = "correlate-strangeness/sameEvent/";
      if(nReg>1){
        histoName+=region[i];
        histoName+="/";
      }   
      histoName+=particle[j];
      cout << histoName << endl;
      hNSameFull[i][j] = GetTHnF(file,Form("Same_%s_%s_Expanded",particle[j].Data(),region[i].Data()),histoName.Data(),false);
      hNSameFull[i][j]->Write();
    }
  }
   
 for (size_t j = 0; j < nPart; j++) {
    for (size_t i = 0; i < nReg; i++) {
//3
      histoName = "h-strange-correlation/mixedEvent/";
      //histoName = "correlate-strangeness/mixedEvent/";
      if(nReg>1){
        histoName+=region[i];
        histoName+="/";
      }
      histoName+=particle[j];
      cout << histoName << endl;
      hNSameFull[i][j] = GetTHnF(file,Form("Mixed_%s_%s_Expanded",particle[j].Data(),region[i].Data()),histoName.Data(),false);
      hNSameFull[i][j]->Write();
    }
  }  
  
fileNew->Close();
}
