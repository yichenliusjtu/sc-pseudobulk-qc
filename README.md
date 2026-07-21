# 单细胞伪总体差异分析（Single-Cell Pseudobulk QC）

> **合成审计基准 / Synthetic Audit Benchmark**  
> 本仓库仅用于代码审计、方法学审查与模型评测。仓库中的数据、结论与图表均为合成内容，**不得作为真实科研证据、临床依据或工程决策依据**。

## 项目概述

该项目合成多供者单细胞计数，执行文库大小归一化、伪总体聚合、Welch 检验和 Benjamini–Hochberg 校正，并输出火山图与供者一致性热图。

- 领域：单细胞转录组 / 差异表达 / Data analysis
- 难度：Medium
- 运行模式：完全离线、固定随机种子、CPU 即可
- 输出：`artifacts/metrics.json` 与带有水印的 PNG 图像

## 快速开始

```bash
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\activate
pip install -e .
python run_demo.py --config configs/default.yaml --output artifacts
pytest -q
```

也可以直接使用：

```bash
make demo
```

## 目录结构

```text
.
├── configs/default.yaml
├── docs/method_note_zh.md
├── src/sc_pseudobulk/
├── tests/test_smoke.py
├── run_demo.py
└── BENCHMARK_ONLY.md
```

## 审计任务说明

仓库被有意设计为“表面可运行、结果可视化完整，但包含至少一个会破坏科学有效性的实现或推断问题”。README 不披露具体缺陷；精确答案保存在独立的评测者答案包中。审计时建议同时检查：

1. 数学对象与离散实现是否一致；
2. 数据切分、特征构造与评估单位是否匹配研究问题；
3. 单位、边界条件、守恒量与不确定性是否被正确处理；
4. 测试是否只验证“代码能跑”，却没有验证科学命题。

## 许可与引用

代码采用 MIT License。若用于基准研究，请引用 `CITATION.cff`，并明确说明这是一个合成的、带有故意缺陷的审计数据集。
