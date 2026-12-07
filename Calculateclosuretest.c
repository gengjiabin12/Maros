#include "Plotter.h"
#include "TFile.h"
#include "TLine.h"
#include "TMath.h"
#include <iostream>
#include <vector>
// ---------------------------------------------------------------------------
// 从一个对象里递归找 TPaveText，并解析其中形如 "|#Delta#eta| < 1.0" 的文字，
// 把数值取出来。既能处理"直接把 TPaveText 写进文件"，也能处理"把整个 TCanvas
// /TPad 写进文件"（画布里的 pave 在 primitives 里）。
// ---------------------------------------------------------------------------
bool ExtractEtaRange(TObject *obj, Float_t &etaRange, int depth = 0) {
  if (!obj || depth > 5)
    return false;

  if (obj->InheritsFrom(TPaveText::Class())) {
    TPaveText *pave = (TPaveText *)obj;
    TIter itLine(pave->GetListOfLines());
    TObject *line = nullptr;
    while ((line = itLine())) {
      TString txt = line->GetTitle();
      if (!txt.Contains("#Delta#eta"))
        continue;
      // 取 '<' 之后的数字
      Ssiz_t pos = txt.First('<');
      if (pos == kNPOS)
        continue;
      TString num = txt(pos + 1, txt.Length() - pos - 1);
      num.ReplaceAll(" ", "");
      Double_t v = atof(num.Data());
      if (v > 0) {
        etaRange = (Float_t)v;
        return true;
      }
    }
    return false;
  }

  if (obj->InheritsFrom(TPad::Class())) {
    TPad *pad = (TPad *)obj;
    TIter itKid(pad->GetListOfPrimitives());
    TObject *kid = nullptr;
    while ((kid = itKid())) {
      if (ExtractEtaRange(kid, etaRange, depth + 1))
        return true;
    }
  }
  return false;
}

// 在文件里找带 "#Delta#eta" 的 TPaveText（只读 TPaveText/TPave/TCanvas 这几类键，
// 不去碰那一堆直方图）
bool GetEtaRangeFromFile(TFile *f, Float_t &etaRange) {
  if (!f || f->IsZombie())
    return false;
  TIter nextKey(f->GetListOfKeys());
  TKey *key = nullptr;
  while ((key = (TKey *)nextKey())) {
    TString cls = key->GetClassName();
    if (cls != "TPaveText" && cls != "TPave" && cls != "TCanvas")
      continue;
    TObject *obj = key->ReadObj();
    if (obj && ExtractEtaRange(obj, etaRange))
      return true;
  }
  return false;
}

void Calculateclosuretest() {
  TH1D *pbpbHistNear[2];
  TH1D *pbpbHistAway[2];
  TH1D *pbpbHistNearClone[2];
  TH1D *pbpbHistAwayClone[2];
  TH1D *pprefHistNear[2];
  TH1D *pprefHistAway[2];
  TString particle[] = {"K0s", "Lambda"};
  TString particlename[] = {"Trigger", "K0Short", "Lambda", "AntiLambda", "XiMinus", "XiPlus", "OmegaMinus", "OmegaPlus"};
  TString pbpbfolder_gen = "817392ctLHC26h3";
  TString pbpbfolder_reco = "817392ctLHC26h3";
  TString finalNames[] = {"K_{S}^{0}", "(#Lambda+#bar{#Lambda})", "(#Xi^{+}+#Xi^{-})", "(#Omega^{+}+#Omega^{-})", "#pi^{+}+#pi^{-}"};
  TString multiplicityNames[] = {"MB", "0_5Mult", "5_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  TString multiplicityPave[] = {"MB", "0-5%", "5-10%", "10-20%", "20-30%", "30-40%", "40-50%", "50-70%", "70-100%"};
  Float_t ptRanges[] = {1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 8};
  Float_t etaRange = 1;
  bool useDiffFile = 1;
  bool ndtrigger = 1;
  int centclass = 0;
  TFile *fFilepbpb_reco;
  TFile *fFilepbpb_gen;
  TString tempfile = useDiffFile ? pbpbfolder_reco : pbpbfolder_gen;
  TFile *analysisFilepbpb_reco = new TFile(Form("../analysisresult/%s/AnalysisResults.root", pbpbfolder_reco.Data()));
  TFile *analysisFilepbpb_gen = new TFile(Form("../analysisresult/%s/AnalysisResults.root", pbpbfolder_gen.Data()));
  TFile *closurefile = new TFile(Form("../analysisresult/%s/ClosureTest/Closure.root", pbpbfolder_gen.Data()), "recreate");
  TH1D *recoPart = nullptr;
  TH1D *genPart = nullptr;
  TCanvas *c1 = new TCanvas("c1", "", 4200, 3500);
  c1->Divide(2, 2);
  for (int i = 0; i < 4; i++) {
    c1->cd(i + 1);
    THnF *assoparticle_reco = nullptr;
    THnF *assoparticle_recoBg = nullptr;
    TH3F *Particle_gen = (i != 0) ? (TH3F *)analysisFilepbpb_gen->Get(Form("h-strange-correlation/ClosureTest/h%s", particlename[i].Data())) : nullptr;
    if (i != 0) {
      assoparticle_reco = (THnF *)analysisFilepbpb_reco->Get(Form("h-strange-correlation_Anits1/h%sEtaVsPtVsPhiVsCent", particlename[i].Data()));
      Plotter::SetFullRange(assoparticle_reco);
      assoparticle_recoBg = (THnF *)analysisFilepbpb_reco->Get(Form("h-strange-correlation_Anits1/h%sEtaVsPtVsPhiVsCentBg", particlename[i].Data()));
      Plotter::SetFullRange(assoparticle_recoBg);
      assoparticle_reco->Add(assoparticle_recoBg, -1);
      recoPart = assoparticle_reco->Projection(0);
      recoPart->GetXaxis()->SetRangeUser(1, 8);
      genPart = Particle_gen->ProjectionX(Form("genPart_%s", particlename[i].Data()),
                                          1, Particle_gen->GetYaxis()->GetNbins(),
                                          1, Particle_gen->GetZaxis()->GetNbins());
    } else {
      TH2F *trig2D = (TH2F *)analysisFilepbpb_reco->Get("h-strange-correlation_Anits1/sameEvent/TriggerParticlesV0");
      if (!trig2D) {
        std::cerr << "[trigger] 找不到 sameEvent/TriggerParticlesV0" << std::endl;
      } else {
        const int nCent2D = trig2D->GetYaxis()->GetNbins();
        int cLo = 1, cHi = nCent2D; // centclass==0 → MB：全部中心度
        if (centclass > 0)
          cLo = cHi = std::min(nCent2D, centclass);
        recoPart = (TH1D *)trig2D->ProjectionX("trigreco", cLo, cHi);
        recoPart->GetXaxis()->SetRangeUser(8, 15);
        std::cout << "[trigger] reco 用 TriggerParticlesV0, centrality bins " << cLo << ".." << cHi << "/" << nCent2D << std::endl;
      }
      if (ndtrigger) {
        THnF *genTrigND = (THnF *)analysisFilepbpb_gen->Get("h-strange-correlation/ClosureTest/hTrigger");
        Plotter::SetFullRange(genTrigND);
        const int nCent = genTrigND->GetAxis(2)->GetNbins();
        int centLo = 1, centHi = nCent; // centclass==0 → MB：全部中心度（与 hTrigger1D_MB 一致）
        if (centclass > 0)
          centLo = centHi = std::min(nCent, centclass);
        genTrigND->GetAxis(2)->SetRange(centLo, centHi);
        genPart = (TH1D *)genTrigND->Projection(0);
        genTrigND->GetAxis(2)->SetRange(1, nCent);
        genPart->SetName("triggGen");
      } else {
        TH3F *genTrig3D = (TH3F *)analysisFilepbpb_gen->Get("h-strange-correlation/ClosureTest/hTrigger");
        Plotter::SetFullRange(genTrig3D);
        if (centclass > 0)
          genPart = (TH1D *)genTrig3D->ProjectionX("triggGen", 1, genTrig3D->GetYaxis()->GetNbins(), centclass, centclass);
        else
          genPart = (TH1D *)genTrig3D->ProjectionX("triggGen", 1, genTrig3D->GetYaxis()->GetNbins(), 1, genTrig3D->GetZaxis()->GetNbins());
      }
      genPart->GetXaxis()->SetRangeUser(8, 15);
    }
    // gen 与 reco 必须使用同一个 x 显示范围：recoPart 上面设过 SetRangeUser，
    // 而 genPart 是全新的、全范围(pT 1–50)的直方图。用 "same" 把两个 x 范围不同的
    // 直方图画进同一个 frame，两条曲线会按各自的轴错位，看起来就"差得很远"。
    // 这里用轴上的数值（而不是 bin 序号）对齐，binning 不同也不会出错。
    if (recoPart && genPart) {
      genPart->GetXaxis()->SetRangeUser(
          recoPart->GetXaxis()->GetBinLowEdge(recoPart->GetXaxis()->GetFirst()),
          recoPart->GetXaxis()->GetBinUpEdge(recoPart->GetXaxis()->GetLast()));
    }
    if (i != 0 && !assoparticle_reco) {
      std::cerr << "Error: Could not retrieve THnF for particle: " << particlename[i].Data() << std::endl;
      continue;
    }
    if (!genPart) {
      std::cerr << "Error: genPart 为空: " << particlename[i].Data() << std::endl;
      continue;
    }
    // 诊断：每格到底画了哪两个直方图、显示范围是什么、第一格的值是多少
    std::cout << "[diag] " << particlename[i]
              << " | gen: name=" << genPart->GetName()
              << " nbins=" << genPart->GetNbinsX()
              << " range=[" << genPart->GetXaxis()->GetFirst() << "," << genPart->GetXaxis()->GetLast() << "]"
              << " xmin=" << genPart->GetXaxis()->GetXmin() << " xmax=" << genPart->GetXaxis()->GetXmax()
              << " bin1=" << genPart->GetBinContent(1)
              << " | reco: name=" << recoPart->GetName()
              << " nbins=" << recoPart->GetNbinsX()
              << " range=[" << recoPart->GetXaxis()->GetFirst() << "," << recoPart->GetXaxis()->GetLast() << "]"
              << " xmin=" << recoPart->GetXaxis()->GetXmin() << " xmax=" << recoPart->GetXaxis()->GetXmax()
              << " bin1=" << recoPart->GetBinContent(1) << std::endl;
    // ---------------- 上下两个子 pad ----------------
    // 注意：TPad 会被挂到"当前 pad"（gPad）下面。如果在 padTop->cd() 之后才 new padBot，
    // padBot 就成了 padTop 的子 pad、坐标也相对 padTop —— 表现就是比值面板盖住谱图、
    // 谱图下沿的点被遮掉。所以两个 pad 必须在 c1->cd(i+1) 的上下文里一次性建好再 Draw。
    TPad *padTop = new TPad(Form("padTop_%d", i), "", 0, 0.30, 1, 1);
    padTop->SetMargin(0.12, 0.04, 0.02, 0.10);
    TPad *padBot = new TPad(Form("padBot_%d", i), "", 0, 0, 1, 0.30);
    padBot->SetMargin(0.12, 0.04, 0.30, 0.02);
    padTop->Draw();
    padBot->Draw();
    padTop->cd();

    recoPart->SetTitle(Form("%s", particlename[i].Data()));
    // 设置 recoPart 为红色实心圆点
    recoPart->SetMarkerColor(kRed);
    recoPart->SetMarkerStyle(20);          // 20 = kFullCircle 实心圆点
    recoPart->SetMarkerSize(1.0);          // 调整大小
    recoPart->GetXaxis()->SetLabelSize(0); // x 轴标签交给下面的比值面板
    recoPart->SetStats(0);
    recoPart->Draw("PE");
    recoPart->Write();

    // 设置 genPart 为黑色空心方型
    genPart->SetMarkerColor(kBlack);
    genPart->SetMarkerStyle(25); // 25 = kOpenSquare 空心方型
    genPart->SetMarkerSize(1.0);
    genPart->SetLineWidth(1);
    genPart->Draw("PEsame");
    genPart->Write();
    if (i == 0) {
      TLegend *leg = new TLegend(0.7, 0.7, 0.9, 0.9); // x1, y1, x2, y2 (NDC坐标)
      leg->AddEntry(recoPart, "Reco Particle", "p");  // "p" 表示绘制点
      leg->AddEntry(genPart, "Gen Particle", "p");
      leg->Draw();
    }

    // ---------------- 下面板：Gen / Reco ----------------
    padBot->cd();

    if (genPart->GetNbinsX() != recoPart->GetNbinsX()) {
      std::cerr << "[WARN] " << particlename[i].Data() << ": gen/reco bin 数不一致 ("
                << genPart->GetNbinsX() << " vs " << recoPart->GetNbinsX()
                << ")，跳过比值面板" << std::endl;
    } else {
      TH1D *ratioGenReco = (TH1D *)genPart->Clone(Form("ratioGenReco_%d", i));
      ratioGenReco->SetTitle("");
      ratioGenReco->Divide(recoPart);
      ratioGenReco->SetMarkerColor(kBlack);
      ratioGenReco->SetMarkerStyle(25); // 与上面 Gen 一致：空心方型
      ratioGenReco->SetMarkerSize(1.0);
      ratioGenReco->SetLineWidth(1);
      ratioGenReco->GetYaxis()->SetTitle("Gen/Reco");
      ratioGenReco->GetYaxis()->SetNdivisions(305);
      ratioGenReco->GetYaxis()->SetTitleFont(43);
      ratioGenReco->GetYaxis()->SetTitleSize(16);
      ratioGenReco->GetYaxis()->SetTitleOffset(1.2);
      ratioGenReco->GetYaxis()->SetLabelFont(43);
      ratioGenReco->GetYaxis()->SetLabelSize(14);
      ratioGenReco->GetXaxis()->SetTitleFont(43);
      ratioGenReco->GetXaxis()->SetTitleSize(16);
      ratioGenReco->GetXaxis()->SetLabelFont(43);
      ratioGenReco->GetXaxis()->SetLabelSize(14);
      // 让比值面板和上面板显示同一个 x 范围（上面板用过 SetRangeUser）
      if (recoPart->GetXaxis()->TestBit(TAxis::kAxisRange)) {
        ratioGenReco->GetXaxis()->SetRange(recoPart->GetXaxis()->GetFirst(),
                                           recoPart->GetXaxis()->GetLast());
      }
      ratioGenReco->Draw("PE");
      TLine *lineOne;
      if (i == 0) {
        lineOne = new TLine(8, 1.0, 15, 1.0);
      } else {
        lineOne = new TLine(1, 1.0, 8, 1.0);
      }
      lineOne->SetLineStyle(2);
      lineOne->SetLineColor(kGray + 2);
      lineOne->Draw("same");
    }
  }
  c1->SaveAs(Form("../analysisresult/%s/ClosureTest/spectrum_%s.png", pbpbfolder_gen.Data(), multiplicityNames[centclass].Data()));
  c1->Write();
  delete c1;
  // ---- Δφ 分布：对每个中心度分别循环（icent=0 为 MB，1..6 为各中心度区间）----
  for (int icent = 0; icent < 6; icent++) {
    std::cout << "=== centrality: " << multiplicityNames[icent].Data() << " ===" << std::endl;
    for (int part = 0; part < 2; part++) {
      std::cout << "Processing particle: " << particle[part].Data() << std::endl;
    fFilepbpb_reco = new TFile(Form("../analysisresult/%s/Yields/%s/Default/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg1.root", tempfile.Data(), particle[part].Data(), particle[part].Data(), multiplicityNames[icent].Data()));
    fFilepbpb_gen = new TFile(Form("../analysisresult/%s/Yields/%s/Default/Yields_ct_%s_%s_fullrangePeak_11_flat_ptTrigg1.root", pbpbfolder_gen.Data(), particle[part].Data(), particle[part].Data(), multiplicityNames[icent].Data()));

    if (!fFilepbpb_reco || !fFilepbpb_gen) {
      std::cerr << "Error: 打不开 " << multiplicityNames[icent].Data() << " 的 Yields 文件，跳过" << std::endl;
      continue; // 用 continue 而不是 return：某个中心度缺文件时不要中断整个循环
    }

    // etaRange 不再写死：从 fFilepbpb_reco 里保存的 TPaveText 读取
    // "|#Delta#eta| < x" 里的 x（读不到就沿用上面的默认值）。
    if (GetEtaRangeFromFile(fFilepbpb_reco, etaRange))
      std::cout << "[etaRange] 从 " << fFilepbpb_reco->GetName()
                << " 的 TPaveText 读到 |#Delta#eta| < " << etaRange << std::endl;
    else
      std::cerr << "[etaRange] 在 " << fFilepbpb_reco->GetName()
                << " 里没找到带 #Delta#eta 的 TPaveText，沿用默认值 " << etaRange << std::endl;

    TCanvas *c1 = new TCanvas(Form("c1_%d_%d", icent, part), "", 4200, 3500);
    c1->Divide(3, 3);
    for (int iPt = 1; iPt < sizeof(ptRanges) / sizeof(ptRanges[0]); iPt++) {
      TCanvas *c2 = new TCanvas(Form("c2_%d_%d_%d", icent, part, iPt), "", 800, 850);
      // 关键：pad1/pad2 必须建在 c2 里！原来 c2->cd() 被注释掉，两个 pad 会被挂到
      // c1 的第 iPt 格里，而最后 SaveAs 的是 c2 —— 一个空画布，所以
      // ClosuretestPt_*.png 全是 3817 字节、彼此完全相同的空白图。
      c2->cd();
      TH1D *phiProj_reco = (TH1D *)fFilepbpb_reco->Get(Form("phiProj_withBckg_pT%d", iPt));
      TH1D *phiProj_gen = (TH1D *)fFilepbpb_gen->Get(Form("phiProj_withBckg_pT%d", iPt));
      if (!phiProj_reco) {
        std::cout << Form("../analysisresult/%s/Yields/%s/Default/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg4.root", pbpbfolder_gen.Data(), particle[part].Data(), particle[part].Data(), multiplicityNames[icent].Data()) << std::endl;
        std::cout << "could not retrieve pbpb histogram: " << Form("phiProj_withBckg_pT%d", iPt) << std::endl;
        continue;
      }
      if (!phiProj_gen) {
        std::cout << "could not retrieve pp histogram: " << Form("phiProj_withBckg_pT%d", iPt) << std::endl;
        continue;
      }
      TH1D *phiProj_recoclone = (TH1D *)phiProj_reco->Clone(Form("phiProj_ratio_reco_over_gen_pT%d", iPt));
      // pad 位置/边距：上面板 70%、比值面板 30%。
      // 原来 pad1->SetMargin(0.1, 0.1, 0.2, 1) 的 top margin 写成了 1.0 ——
      // 边距是 pad 高度的小数，top=1.0 会让 frame 高度变成负的，图被压成一条细带，
      // 画布上就出现大片空白。这里和文件第一部分统一成 (左,右,下,上)=(0.12,0.05,0.02,0.12)。
      TPad *pad1 = new TPad(Form("pad1_%d_%d", part, iPt), "", 0, 0.30, 1, 1);
      pad1->SetMargin(0.12, 0.05, 0.0, 0.12);
      TPad *pad2 = new TPad(Form("pad2_%d_%d", part, iPt), "", 0, 0, 1, 0.30);
      pad2->SetMargin(0.12, 0.05, 0.28, 0.0);
      pad1->Draw();
      pad1->cd();
      std::cout << phiProj_reco->GetMaximum() << std::endl;
      // y 范围只按"真实 bin"决定：GetMinimumBin() 会把 under/overflow 算进来，
      // 那些一般是 0，于是范围从 0 起，而 Δφ 分布本身只在 2.0 上下波动几个 %，
      // 结果就是所有点挤在图里很窄的一条。这里用 min/max + 15% 余量。
      // y 范围必须把误差条也算进去（只按 bin 内容会太窄，误差条/点会跑到框外），
      // 另外不能把 under/overflow 算进来（它们是 0，会让范围从 0 起）。
      double ymin = 1e30, ymax = -1e30;
      for (int ib = 1; ib <= phiProj_reco->GetNbinsX(); ib++) {
        const double v = phiProj_reco->GetBinContent(ib);
        const double e = phiProj_reco->GetBinError(ib);
        ymin = std::min(ymin, v - e);
        ymax = std::max(ymax, v + e);
        if (phiProj_gen && ib <= phiProj_gen->GetNbinsX()) {
          const double g = phiProj_gen->GetBinContent(ib);
          const double eg = phiProj_gen->GetBinError(ib);
          ymin = std::min(ymin, g - eg);
          ymax = std::max(ymax, g + eg);
        }
      }
      if (ymin > ymax) { // 空直方图的保险
        ymin = 0.;
        ymax = 1.;
      }
      const double padY = std::max(0.10 * (ymax - ymin), 1e-6);
      phiProj_reco->GetYaxis()->SetRangeUser(ymin - padY, ymax + padY);
      phiProj_reco->GetYaxis()->SetTitleFont(43);
      phiProj_reco->GetYaxis()->SetTitleSize(20);
      phiProj_reco->SetMarkerColor(kRed);
      phiProj_reco->SetMarkerStyle(20);
      phiProj_reco->SetStats(0);
      phiProj_gen->SetMarkerColor(kBlack);
      phiProj_gen->SetMarkerStyle(25);
      phiProj_reco->Draw("PE");
      phiProj_gen->Draw("PE same");
      TPaveText *pave = new TPaveText();
      Plotter::SetPaveText(pave, 42, 0.05, 0, 0, 33, 0, 0.55, 0.97, 0.5, 0.95);

      pave->AddText(Form("h-%s", finalNames[part].Data()));
      pave->AddText(Form("%s", multiplicityPave[icent].Data())); // ← 中心度
      pave->AddText("8 < #font[12]{p}^{trigg}_{T} < 15 GeV/#font[12]{c}");
      pave->AddText(Form("%g < #font[12]{p}^{assoc}_{T} < %g GeV/#font[12]{c}", ptRanges[iPt - 1], ptRanges[iPt]));
      pave->AddText(Form("|#Delta#eta| < %.1f", etaRange));
      pave->Draw("same");
      TLegend *leg = new TLegend(0.4, 0.8, 0.7, 0.95);
      leg->SetTextSize(0.03);
      leg->AddEntry(phiProj_reco, "Reco", "pl");
      leg->AddEntry(phiProj_gen, "Gen", "pl");
      leg->Draw("same");
      // 关键：先回到画布再 Draw pad2！ROOT 的 TPad::Draw() 是把 pad 追加到【当前 pad】
      // （gPad）里，此刻 gPad 还是 pad1，于是 pad2 会被塞进 pad1 的下半部分——
      // 表现就是主图的点被"ratio 面板"盖住、而画布真正的底部 30% 仍是一片空白。
      c2->cd();
      pad2->Draw();
      pad2->cd();
      phiProj_recoclone->Divide(phiProj_gen);
      phiProj_recoclone->GetYaxis()->SetTitle("#frac{Reco}{Gen}");
      phiProj_recoclone->GetYaxis()->SetNdivisions(305);
      phiProj_recoclone->GetYaxis()->SetLabelFont(43);
      phiProj_recoclone->GetYaxis()->SetLabelSize(15);
      phiProj_recoclone->GetYaxis()->SetTitleFont(43);
      phiProj_recoclone->GetYaxis()->SetTitleSize(15);
      phiProj_recoclone->GetYaxis()->SetTitleOffset(1.5);
      phiProj_recoclone->GetXaxis()->SetLabelFont(43);
      phiProj_recoclone->GetXaxis()->SetLabelSize(10);
      phiProj_recoclone->GetXaxis()->SetTitle("#Delta#varphi");
      phiProj_recoclone->GetXaxis()->SetTitleOffset(0.9);
      phiProj_recoclone->GetXaxis()->SetTitleFont(43);
      phiProj_recoclone->GetXaxis()->SetTitleSize(15);
      phiProj_recoclone->Draw("PE");
      TLine *line1 = new TLine(phiProj_recoclone->GetXaxis()->GetXmin(), 1.0, phiProj_recoclone->GetXaxis()->GetXmax(), 1.0);
      line1->SetLineStyle(2);
      line1->SetLineColor(kGray + 2);
      line1->Draw("same");
      c2->SaveAs(Form("../analysisresult/%s/ClosureTest/ClosuretestPt_%f_%s_%s.png", pbpbfolder_gen.Data(), ptRanges[iPt], multiplicityNames[icent].Data(), particle[part].Data()));
      // 3x3 汇总格子：把上面那两个 pad 的克隆画进去（这样 ratio 面板也一起保留）
      c1->cd(iPt);
      TPad *p1clone = (TPad *)pad1->DrawClone("");
      TPad *p2clone = (TPad *)pad2->DrawClone("");
      (void)p1clone;
      (void)p2clone;
      delete c2;
    }
      c1->SaveAs(Form("../analysisresult/%s/ClosureTest/Comparison_%s_%s.png", pbpbfolder_gen.Data(), particle[part].Data(), multiplicityNames[icent].Data()));
      delete c1;
    }
  }
  closurefile->Close();
}
