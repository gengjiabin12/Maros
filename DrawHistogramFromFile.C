// DrawHistogramFromFile.C
// 用法：root -l -b -q 'DrawHistogramFromFile.C("your_file.root", "hist_name")'

void DrawHistogramFromFile(const char* filename = "/Users/cuikai/Desktop/h-Strangeness/data/Yields/Lam/Default/Yields_Lam_MB_fullrangePeak_11_flat_ptTrigg0.root", const char* histname = "fHistSecond") {
    // 打开文件
    TFile* file = TFile::Open(filename, "READ");
    if (!file || file->IsZombie()) {
        Error("DrawHistogramFromFile", "无法打开文件 %s", filename);
        return;
    }

    // 获取 TH1D 对象
    TH1D* hist = dynamic_cast<TH1D*>(file->Get(histname));
    if (!hist) {
        Error("DrawHistogramFromFile", "无法找到 TH1D %s", histname);
        file->Close();
        return;
    }

    // 克隆一下，避免文件关闭后对象被删除
    TH1D* h = (TH1D*)hist->Clone("h_clone");

    // 创建画布
    TCanvas* c = new TCanvas("c", "Histogram Drawer", 800, 600);
    c->SetMargin(0.15, 0.05, 0.15, 0.05);  // 左右下上

    // 设置样式
    h->SetLineColor(kBlue + 2);
    h->SetLineWidth(2);
    h->SetMarkerStyle(20);
    h->SetMarkerColor(kBlue + 2);

    //h->SetTitle("Feed Down Fraction");
    //h->GetXaxis()->SetTitle("X axis title");
    //h->GetYaxis()->SetTitle("Y axis title");

    // 绘图
    h->Draw("p");

    // 添加图例
    TLegend* legend = new TLegend(0.65, 0.75, 0.88, 0.88);  // x1, y1, x2, y2
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->AddEntry(h, histname, "l");
    //legend->Draw();
        TPaveText *pave = new TPaveText();
        //Plotter::SetPaveText(pave,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
        // 设置 TPaveText 的属性
      pave->SetTextFont(42);                // 设置字体
      pave->SetTextSize(0.04);              // 设置字体大小
      pave->SetFillStyle(0);                // 设置填充样式
      pave->SetFillColor(0);                // 设置填充颜色
      pave->SetTextAlign(33);               // 设置文本对齐方式
      pave->SetBorderSize(0);               // 设置边框大小
      pave->SetX1NDC(0.6);                 // 设置 NDC 坐标 x1
      pave->SetX2NDC(0.9);                 // 设置 NDC 坐标 x2
      pave->SetY1NDC(0.60);                 // 设置 NDC 坐标 y1
      pave->SetY2NDC(0.9);                 // 设置 NDC 坐标 y2
        pave->AddText("ALICE, Work in Progress");
  pave->AddText("pp, 13.6 TeV");
  pave->AddText(Form("MB"));
  //pave->AddText(Form("h-Lambda"));
  pave->AddText(Form("2 < #font[52]{p}^{trigg}_{T} < 4 GeV/#font[52]{c}"));
  pave->AddText("|#Delta#eta| < 1.1");
  //pave->AddText(Form("|#Delta#eta| < %.1f",etaRange));
  pave->Draw("same");
    // 保存图像
    c->SaveAs("~/Desktop/feeddown.pdf");
    c->SaveAs("~/Desktop/feeddown.png");

    // 关闭文件
    file->Close();
}

