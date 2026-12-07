#!/bin/bash

# 循环参数 0 到 3，每个数字执行两遍
for i in 0 1 2 3; do
    for j in 1 2; do
        echo "运行: root -l CalculateEfficiencyNdim.c($i) (第 ${j} 次)"
        root -l -q "CalculateEfficiencyNdim.c($i)"
    done
done

echo "完成！"