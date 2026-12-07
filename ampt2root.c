// 将当前 AMPT 2.51 的 11 列事件头格式转换为 ROOT。
// 用法：root -l -b -q 'ampt2root.c()'

#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TSystem.h"
#include "TTree.h"

void ampt2root(const char *infile = "/home/mima/下载/ampt-v1_51-v2_51/Ampt-v1.51-v2.51/ana/ampt.dat",
               const char *outfile = "/home/mima/下载/ampt-v1_51-v2_51/Ampt-v1.51-v2.51/rootfile/ampt.root") {
  std::ifstream fin(infile);
  if (!fin.is_open()) {
    std::cerr << "无法打开输入文件: " << infile << std::endl;
    return;
  }

  const std::string outdir = gSystem->DirName(outfile);
  if (gSystem->AccessPathName(outdir.c_str()) &&
      gSystem->mkdir(outdir.c_str(), true) != 0) {
    std::cerr << "无法创建输出目录: " << outdir << std::endl;
    return;
  }
  std::unique_ptr<TFile> fout(TFile::Open(outfile, "RECREATE"));
  if (!fout || fout->IsZombie() || !fout->IsWritable()) {
    std::cerr << "无法创建输出文件: " << outfile << std::endl;
    return;
  }

  Int_t evtNo = 0, testNo = 0, nPart = 0;
  Int_t npp = 0, npt = 0, nesp = 0, ninesp = 0, nest = 0, nColl = 0;
  Double_t b = 0., phiRP = 0.;

  // vector 分支自行记录每个事件的粒子数，无需额外存储 nPart 分支。
  const Int_t MaxPart = 200000;
  std::vector<Int_t> pid;
  std::vector<Double_t> px, py, pz;

  TTree tree("ampt", "AMPT event tree");
  tree.Branch("evtNo", &evtNo, "evtNo/I");
  tree.Branch("pid", &pid);
  tree.Branch("px", &px);
  tree.Branch("py", &py);
  tree.Branch("pz", &pz);

  Long64_t nEvents = 0, lineNo = 0;
  std::string line, extra;
  while (std::getline(fin, line)) {
    ++lineNo;
    if (line.find_first_not_of(" \t\r") == std::string::npos)
      continue;

    // 逐行读取，防止事件头字段数量错误导致整个文件错位。
    std::istringstream header(line);
    if (!(header >> evtNo >> testNo >> nPart >> b >> npp >> npt >> nesp >> ninesp >> nest >> nColl >> phiRP) ||
        (header >> extra)) {
      std::cerr << "第 " << lineNo << " 行事件头格式错误，应为11列" << std::endl;
      return;
    }
    if (nPart < 0 || nPart > MaxPart) {
      std::cerr << "事件 " << evtNo << " 的粒子数 " << nPart
                << " 不在允许范围 0~" << MaxPart << std::endl;
      return;
    }

    pid.resize(nPart);
    px.resize(nPart);
    py.resize(nPart);
    pz.resize(nPart);
    for (Int_t i = 0; i < nPart; ++i) {
      if (!std::getline(fin, line)) {
        std::cerr << "事件 " << evtNo << " 粒子数据不完整，第 "
                  << i + 1 << "/" << nPart << " 个粒子缺失" << std::endl;
        return;
      }
      ++lineNo;
      std::istringstream particle(line);
      // 质量和时空坐标仅读过、检查格式，不写入 ROOT。
      Double_t mass, x, y, z, t;
      if (!(particle >> pid[i] >> px[i] >> py[i] >> pz[i] >> mass >> x >> y >> z >> t) ||
          (particle >> extra)) {
        std::cerr << "第 " << lineNo << " 行粒子数据格式错误，事件 "
                  << evtNo << "，应为9列" << std::endl;
        return;
      }
    }

    if (tree.Fill() < 0) {
      std::cerr << "事件 " << evtNo << " 写入 ROOT 失败" << std::endl;
      return;
    }
    ++nEvents;
    if (nEvents % 1000 == 0)
      std::cout << "已处理 " << nEvents << " 个事件" << std::endl;
  }
  if (!fin.eof()) {
    std::cerr << "读取输入文件失败，第 " << lineNo << " 行之后" << std::endl;
    return;
  }

  fout->cd();
  if (tree.Write() <= 0) {
    std::cerr << "保存 ROOT 树失败: " << outfile << std::endl;
    return;
  }
  // tree 在 fout 关闭前析构，由 TFile 析构完成文件关闭。
  std::cout << "共处理 " << nEvents << " 个事件" << std::endl;
  std::cout << "输出文件: " << outfile << std::endl;
}
