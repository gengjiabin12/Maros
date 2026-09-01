void compareclosuretest()
{
    TH1D *pbpbHistNear[2];
    TH1D *pbpbHistAway[2];
    TH1D *pbpbHistNearClone[2];
    TH1D *pbpbHistAwayClone[2];
    TH1D *pprefHistNear[2];
    TH1D *pprefHistAway[2];
    TString particle[] = {"K0s", "Lambda"};
    TString ppreffolder = "692635Cppref24aq_pass1_mediumv0";
    TString pbpbfolder = "693769Cpbpbv0all";
    TString finalNames[] = {"K_{S}^{0}", "(#Lambda+#bar{#Lambda})", "(#Xi^{+}+#Xi^{-})", "(#Omega^{+}+#Omega^{-})", "#pi^{+}+#pi^{-}"};
    TString multiplicityNames[] = {"MB", "0_5Mult", "5_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
    Float_t ptRanges[] = {0, 1, 2, 3, 4, 6, 8, 10, 12, 15};
    Float_t etaRange = 1;
    TFile *genfile = new TFile(Form("../analysisresult/%s/Yields/K0s/Default/Iaa_%s.root", pbpbfolder.Data(), multiplicityNames[1].Data()), "recreate");
    TFile *refile = new TFile(Form("/home/mima/下载/Macros/analysisresult/%s/AnalysisResults.root", pbpbfolder.Data()));

}