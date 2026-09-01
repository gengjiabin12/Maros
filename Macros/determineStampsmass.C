TH1F *ConvertTH1ToTH1F(TH1 *h, const char *newname = nullptr)
{
  if (!h)
  {
    std::cerr << "Error: input histogram is null!" << std::endl;
    return nullptr;
  }

  // 如果本身就是 TH1F，不转换
  if (h->InheritsFrom(TH1F::Class()))
  {
    std::cout << "Histogram " << h->GetName()
              << " is already TH1F, no conversion needed."
              << std::endl;

    return (TH1F *)h;
  }

  // 检查是否是 TH1D
  if (!h->InheritsFrom(TH1D::Class()))
  {
    std::cerr << "Error: histogram is neither TH1F nor TH1D!"
              << std::endl;
    return nullptr;
  }

  TH1D *hD = (TH1D *)h;

  int nbins = hD->GetNbinsX();

  // 保存不等间隔 bin edge
  std::vector<double> xbins(nbins + 1);

  for (int i = 0; i <= nbins; i++)
  {
    xbins[i] = hD->GetXaxis()->GetBinLowEdge(i + 1);
  }

  // 修正最后一个edge
  xbins[nbins] = hD->GetXaxis()->GetBinUpEdge(nbins);

  // 创建TH1F，保留原来的binning
  TH1F *hF = new TH1F(
      newname ? newname : hD->GetName(),
      hD->GetTitle(),
      nbins,
      xbins.data());

  // 复制内容和误差
  for (int i = 0; i <= nbins + 1; i++)
  { // 包括 underflow/overflow
    hF->SetBinContent(i, hD->GetBinContent(i));
    // hF->SetBinError(i, hD->GetBinError(i));
  }
  return hF;
}
void determineStampsmass()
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
  TString filename = "708162pbpb25anpass1idclassical";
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

    TFile *filev0mass = new TFile(Form("%s/tuple_apass5k0s.root", filepath.Data()), "READ");
    if (!filev0mass || filev0mass->IsZombie())
    {
      std::cerr << "Error: 无法打开文件 " << Form("%stuple_apass5k0s.root", filepath.Data()) << std::endl;
      continue;
    }
    // 获取源文件中的效率直方图对象
    TH1F *k0smassmean = ConvertTH1ToTH1F((TH1F *)filev0mass->Get("hK0ShortMean"));
    k0smassmean->SetName("hK0ShortMean");
    TH1F *k0smasswidth = ConvertTH1ToTH1F((TH1F *)filev0mass->Get("hK0ShortWidth"));
    k0smasswidth->SetName("hK0ShortWidth");

    TH1F *lambdamean = ConvertTH1ToTH1F((TH1F *)filev0mass->Get("hLambdaMean"));
    lambdamean->SetName("hLambdaMean");
    TH1F *lambdawidth = ConvertTH1ToTH1F((TH1F *)filev0mass->Get("hLambdaWidth"));
    lambdawidth->SetName("hLambdaWidth");
    if (!k0smassmean || !k0smasswidth || !lambdamean || !lambdawidth)
    {
      std::cerr << "Error: 无法获取直方图对象 " << std::endl;
      return;
    }
    // cout<<"Opening root file..."<<endl;

    // TH2F *hAccREF = (TH2F *)file->Get("flow-g-f-w-omega-xi/hEtaPhiVtxzREF");
    // TH3F *hAccK0s = (TH3F*) file->Get("flow-g-f-w-omega-xi/hEtaPhiVtxzPOIXi");
    // TH3F *hAccLambda = (TH3F*) file->Get("flow-g-f-w-omega-xi/hEtaPhiVtxzPOILambda");
    // TH3F *hAccXiMinus = (TH3F*) file->Get("flow-g-f-w-omega-xi/hEtaPhiVtxzPOIXi");
    // TH3F *hAccOmegaMinus = (TH3F*) file->Get("flow-g-f-w-omega-xi/hEtaPhiVtxzPOIOmega");

    // hAccREF->SetName("hAccREF");
    // hAccK0s->SetName("hAccK0s");
    // hAccLambda->SetName("hAccLambda");
    // hAccXiMinus->SetName("hAccXiMinus");
    // hAccOmegaMinus->SetName("hAccOmegaMinus");

    cout << "Defining metadata for this run..." << endl;
    map<string, string> metadata; // can be empty
    // metadata.insert(std::pair{"ObjectType", "GFWWeights"});
    metadata.insert(std::pair{"Description", Form("hStrangeCorrelationEff for run %s", Form("%i", runs[ii]))});
    metadata.insert(std::pair{"Author", "jGeng"});

    TList *list = new TList();
    list->Add(k0smassmean);
    list->Add(k0smasswidth);
    list->Add(lambdamean);
    list->Add(lambdawidth);
    // listHistograms->Add(fileREF);
    // listHistograms->Add(hAccK0s);
    // listHistograms->Add(hAccLambda);
    // listHistograms->Add(hAccXiMinus);
    // listHistograms->Add(hAccOmegaMinus);

    cout << "Attempting CCDB upload..." << endl;
    try
    {
      // ccdb_api.storeAsTFileAny(list, Form("Users/j/jgeng/v0demass/%s_lambdaAndAnti", filename.Data()), metadata, 1, 2524604400000);
      ccdb_api.storeAsTFileAny(list, Form("Users/j/jgeng/v0massf/%s", filename.Data()), metadata, 1, 2524604400000);
    }
    catch (std::exception const &e)
    {
      LOG(fatal) << "Failed at CCDB submission!";
    }
    cout << "Finished with upload of run " << runs[ii] << " update! " << endl;
  }
  cout << "Done!" << endl;
}
