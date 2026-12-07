#include <TH1F.h>
#include <TCanvas.h>
#include <TStyle.h>
#include "Style.h"
#include "Plotter.h"



void draw_histogram_with_different_error_and_fill() {
    // 创建一个Canvas
    TCanvas *c1 = Plotter::CreateCanvas("c1");

    // 创建一个TH1F对象，用于绘制填充区域
    TH1F *h1 = new TH1F("h1", "Histogram with Different Error Bars and Fill Area", 50, -4, 4);
    for (int i = 1; i <= 1000; i++) {
        h1->SetBinContent(i, gRandom->Gaus(0, 1));
        h1->SetBinError(i, 0.2); // 为填充区域设置误差
    }

    // 设置填充颜色和样式
    //h1->SetFillColor(kRed - 10);
    h1->SetFillStyle(0); // 设置填充样式

    // 绘制填充区域
    h1->Draw("e2"); // "E2" 绘制带有误差条的填充区域

    // 创建另一个TH1F对象，用于绘制误差条
    TH1F *h2 = (TH1F*)h1->Clone("h2");
    for (int i = 1; i <= 50; i++) {
        h2->SetBinError(i, 0.1); // 为误差条设置不同的误差
    }

    // 绘制误差条和点
    h2->Draw(" same"); // "E1" 绘制误差条和数据点

    // 更新Canvas
    c1->Update();
}

