#!/bin/bash

# 统一分析控制脚本
# 用法：./runAnalysis.sh [是否运行第一部分] [是否运行第二部分] ...
# 示例：
#   ./runAnalysis.sh 1 0    # 仅运行混合修正 
#   ./runAnalysis.sh 0 1    # 仅运行产额计算
#   ./runAnalysis.sh 1 1    # 运行所有部分（默认）

# 配置参数
# ------------------------------
# 通用参数
MULT_CLASSES=(0 1 2 3 4 5 6)  # 显式定义多重数区间
ITYPE_RANGE=(0)                   # 显式定义分析类型范围
resultfolder=("817392ctLHC26h3")     # analysisresults.root所在路径 26.3.6pprefLHC24aq_pass1_medium628099
ifclosuretest=0 # 是否进行闭合测试，1为是，0为否
# 第一部分：混合修正参数
PART1_PARTICLES=("K0Short" "Lambda" "AntiLambda")       # 可扩展：("K0Short" "Lambda" "AntiLambda" "Pion")
# PART1_PARTICLES=("XiMinus" "XiPlus" "OmegaMinus" "OmegaPlus")       # 可扩展：("K0Short" "Lambda" "AntiLambda" "Pion")

PART1_REGIONS=("Signal" "LeftBg" "RightBg") # 质量区间

# 第二部分：产额计算参数
PART2_PARTICLE_RANGE=(0 1)          # 显式定义粒子类型范围
PART2_PT_TRIGG_RANGE=(1)          # 显式定义触发粒子pT区间
PART2_BACKGROUND=(0)              # 显式定义背景处理方式

# 从命令行参数初始化运行标志
RUN_PART1=${1:-1}  # 默认运行第二部分
RUN_PART2=${2:-1}  # 默认运行第三部分
# 未来扩展：RUN_PART3=${3:-0}

# 函数定义
# ------------------------------
if [[ ${ifclosuretest} -eq 1 ]]; then
    # echo "===== Start running ConvolutionClouretest.C ====="
    # root -l -b -q "ConvolutionClouretest.C(2,\"$resultfolder\")"
    PART1_REGIONS=("Signal")
fi

if [[ "$resultfolder" == *ppref* ]]; then
    MULT_CLASSES=(0)
fi

run_mixing_correction() {
  echo "【第一部分】执行混合修正..."
  for particle in "${PART1_PARTICLES[@]}"; do
    for region in "${PART1_REGIONS[@]}"; do
      for mult in "${MULT_CLASSES[@]}"; do
        for itype in "${ITYPE_RANGE[@]}"; do
          echo "处理: $particle, $region, 多重数 $mult, 类型 $itype"
          root.exe -q -b -l "MixingCorrectionNotExpand.C(\"$particle\",\"$region\",$mult,$itype,$ifclosuretest,\"$resultfolder\")"
        done
      done
    done
  done
}

run_yield_calculation() {
  echo "【第二部分】计算产额..."
  for part in "${PART2_PARTICLE_RANGE[@]}"; do
    for ptTriggBin in "${PART2_PT_TRIGG_RANGE[@]}"; do
      for multClass in "${MULT_CLASSES[@]}"; do
        for bckg in "${PART2_BACKGROUND[@]}"; do
          for itype in "${ITYPE_RANGE[@]}"; do
            echo "处理: 粒子类型 $part, 触发pT区间 $ptTriggBin, 多重数 $multClass, 背景 $bckg, 类型 $itype"
            root.exe -q -b -l "CalculateYieldFit.C($part,$ptTriggBin,$multClass,$bckg,$itype,$ifclosuretest,\"$resultfolder\")"
          done
        done
      done
    done
  done
}

# run_iaa_calculation() {
#   root.exe -q -b -l "Calculateiaa.c()"
# }
# 主程序
# ------------------------------
echo "开始分析工作流"
echo "----------------------------------------"

START_TIME=$(date +%s)  # 记录开始时间

# 根据参数运行指定部分
[[ "$RUN_PART1" -eq 1 ]] && run_mixing_correction
[[ "$RUN_PART2" -eq 1 ]] && run_yield_calculation
# run_iaa_calculation
# 未来扩展：[[ "$RUN_PART3" -eq 1 ]] && run_part3_function

# 计算并显示耗时
END_TIME=$(date +%s)
ELAPSED_SEC=$((END_TIME - START_TIME))
printf "总耗时: %02d小时%02d分钟%02d秒\n" \
  $((ELAPSED_SEC/3600)) $((ELAPSED_SEC%3600/60)) $((ELAPSED_SEC%60))

echo "----------------------------------------"
echo "分析流程完成"
