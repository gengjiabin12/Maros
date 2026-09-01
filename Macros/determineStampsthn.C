void determineStampsthn()
{
  /*
  int runs[] = {
      523142, 523148, 523182, 523186, 523298, 523306,
      523308, 523309, 523397, 523399, 523401, 523441,
      523541, 523559, 523669, 523671, 523677, 523728,
      523731, 523779, 523783, 523786, 523788, 523789,
      523792, 523797, 523821, 526463, 526465, 526466,
      526467, 526468, 526486, 526505, 526512, 526525,
      526526, 526528, 526559, 526596, 526606, 526612,
      526639, 526641, 526647, 526649, 526713, 526714,
      526715, 526716, 526719, 526720, 526776, 526886,
      526938, 526963, 526964, 526966, 526967, 526968,
      527015, 527016, 527028, 527031, 527033, 527034,
      527038, 527039, 527041, 527057, 527076, 527109,
      527237, 527240, 527259, 527260, 527261, 527262,
      527349, 527446, 527518, 527523, 527690, 527694,
      527731, 527734, 527736, 527821, 527825, 527826,
      527828, 527848, 527850, 527852, 527863, 527864,
      527865, 527869, 527871, 527895, 527898, 527899,
      527902, 527976, 527978, 527979, 528021, 528026,
      528036, 528094, 528097, 528105, 528107, 528109,
      528110, 528231, 528232, 528233, 528263, 528266,
      528292, 528294, 528316, 528319, 528328, 528329,
      528330, 528332, 528336, 528347, 528359, 528379,
      528381, 528386, 528448, 528451, 528461, 528463,
      528530, 528531, 528534, 528537, 528543, 528602,
      528604, 528617, 528781, 528782, 528783, 528784,
      528798, 528801, 529077, 529078, 529084, 529088,
      529115, 529116, 529117, 529128, 529208, 529209,
      529210, 529211, 529235, 529237, 529242, 529248,
      529252, 529270, 529306, 529317, 529320, 529324,
      529338, 529341, 529450, 529452, 529454, 529458,
      529460, 529461, 529462, 529542, 529552, 529554,
      529662, 529663, 529664, 529674, 529675, 529690,
      529691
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
  TString filename = "/727313MCf3";
  TString filepath = "/home/mima/下载/Macros/analysisresult/";
  filepath += filename;
  o2::ccdb::CcdbApi ccdb_api;
  ccdb_api.init("https://alice-ccdb.cern.ch");
  std::map<string, string> metadataRCT, headers;

  for (int ii = 0; ii < 1; ii++)
  {

    headers = ccdb_api.retrieveHeaders(Form("RCT/Info/RunInformation/%i", runs[ii]), metadataRCT, -1);
    int64_t tsSOR = atol(headers["SOR"].c_str());
    int64_t tsEOR = atol(headers["EOR"].c_str());

    cout << "Run " << runs[ii] << " SOR " << tsSOR << " EOR " << tsEOR << endl;

    cout << "Now performing dedicated object upload... please wait..." << endl;
    cout << "Opening file" << endl;

    TFile *fileTrigger = new TFile(Form("%s/eff/Eff_%s.root", filepath.Data(), name[0].Data()), "READ");
    TFile *fileK0Short = new TFile(Form("%s/eff/Eff_%s.root", filepath.Data(), name[1].Data()), "READ");
    TFile *fileLambda = new TFile(Form("%s/eff/Eff_%s.root", filepath.Data(), name[2].Data()), "READ");
    TFile *fileAntiLambda = new TFile(Form("%s/eff/Eff_%s.root", filepath.Data(), name[3].Data()), "READ");
    if (!fileTrigger)
    {
      std::cerr << "[ERROR] 无法从文件中获取fileTrigger" << std::endl;
    }

    // 获取源文件中的效率直方图对象
    // TH1F *hEfficiencyK0Short = (TH1F *)fileTrigger->Get("h-strange-correlation/hEventSelection");
    TH3F *hEfficiencyTrigger = (TH3F *)fileTrigger->Get("hEfficiencyTriggerMult");
    TH3F *hEfficiencyK0Short = (TH3F *)fileK0Short->Get("hEfficiencyK0ShortMult");
    TH3F *hEfficiencyLambda = (TH3F *)fileLambda->Get("hEfficiencyLambdaMult");
    TH3F *hEfficiencyAntiLambda = (TH3F *)fileAntiLambda->Get("hEfficiencyAntiLambdaMult");

    TH3F *hEfficiencyTriggerError = (TH3F *)fileTrigger->Get("hEfficiencyTriggerMultError");
    TH3F *hEfficiencyK0ShortError = (TH3F *)fileK0Short->Get("hEfficiencyK0ShortMultError");
    TH3F *hEfficiencyLambdaError = (TH3F *)fileLambda->Get("hEfficiencyLambdaMultError");
    TH3F *hEfficiencyAntiLambdaError = (TH3F *)fileAntiLambda->Get("hEfficiencyAntiLambdaMultError");
    if (!hEfficiencyTrigger)
    {
      std::cerr << "[ERROR] 无法从文件中获取TH3F直方图: hEfficiencyTriggerMult;1" << std::endl;
    }
    // TH2F *hEfficiencyLambda = (TH2F *)fileLambda->Get("hEfficiencyLambda;1");
    // TH2F *hEfficiencyAntiLambda = (TH2F *)fileAntiLambda->Get("hEfficiencyAntiLambda;1");
    // cout<<"Opening root file..."<<endl;

    // TH2F *hAccREF = (TH2F *)file->Get("flow-g-f-w-omega-xi/hEtaPhiVtxzREF");
    // TH3F *hAccK0s = (TH3F*) file->Get("flow-g-f-w-omega-xi/hEtaPhiVtxzPOIXi");
    // TH3F *hAccLambda = (TH3F*) file->Get("flow-g-f-w-omega-xi/hEtaPhiVtxzPOILambda");
    // TH3F *hAccXiMinus = (TH3F*) file->Get("flow-g-f-w-omega-xi/hEtaPhiVtxzPOIXi");
    // TH3F *hAccOmegaMinus = (TH3F*) file->Get("flow-g-f-w-omega-xi/hEtaPhiVtxzPOIOmega");

    hEfficiencyTrigger->SetName("hEfficiencyTriggerMult");
    hEfficiencyK0Short->SetName("hEfficiencyK0ShortMult");
    hEfficiencyLambda->SetName("hEfficiencyLambdaMult");
    hEfficiencyAntiLambda->SetName("hEfficiencyAntiLambdaMult");
    hEfficiencyTriggerError->SetName("hEfficiencyUncertaintyTriggerMult");
    hEfficiencyK0ShortError->SetName("hEfficiencyUncertaintyK0ShortMult");
    hEfficiencyLambdaError->SetName("hEfficiencyUncertaintyLambdaMult");
    hEfficiencyAntiLambdaError->SetName("hEfficiencyUncertaintyAntiLambdaMult");
    // hAccOmegaMinus->SetName("hAccOmegaMinus");

    cout << "Defining metadata for this run..." << endl;
    map<string, string> metadata; // can be empty
    // metadata.insert(std::pair{"ObjectType", "GFWWeights"});
    metadata.insert(std::pair{"Description", "hStrangeCorrelationEff 1sigma"});
    metadata.insert(std::pair{"Author", "jGeng"});
    cout << "create list" << endl;
    TList *list = new TList();
    list->Add(hEfficiencyTrigger);
    list->Add(hEfficiencyK0Short);
    list->Add(hEfficiencyLambda);
    list->Add(hEfficiencyAntiLambda);
    list->Add(hEfficiencyTriggerError);
    list->Add(hEfficiencyK0ShortError);
    list->Add(hEfficiencyLambdaError);
    list->Add(hEfficiencyAntiLambdaError);
    // listHistograms->Add(fileREF);
    // listHistograms->Add(hAccK0s);
    // listHistograms->Add(hAccLambda);
    // listHistograms->Add(hAccXiMinus);
    // listHistograms->Add(hAccOmegaMinus);

    cout << "Attempting CCDB upload..." << endl;
    try
    {
      ccdb_api.storeAsTFileAny(list, Form("Users/j/jgeng/thnte/%s", filename.Data()), metadata, 1, 2524604400000);
    }
    catch (std::exception const &e)
    {
      LOG(fatal) << "Failed at CCDB submission!";
    }
    cout << "Finished with upload of run " << runs[ii] << " update! " << endl;
  }
  cout << "Done!" << endl;
}
