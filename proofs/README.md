# Proof modules

按 V5 原文提取独立证明模块，保留数学公式、标签和引用，供审查及后续 Markdown 化；不是整篇论文，也不含 PDF。跨文件引用依据原稿标签（例如 `lem:char` 和 `lem:walsh`），模块不是独立可编译的 TeX 文档。GH 基础构造对 BH 分支也是必要的证明依赖，BH 结论由 `character-map.tex` 推出。

- character-map.tex: 定义和 Fourier 反演。
- family.tex: 一因子分解。
- index12.tex + index12-certificates.tex: 配对与称重构造及参数。
- thresholds.tex: 分组/Weil 证明和固定指标门槛。
- asymptotic.tex: 随机递归与次指数界。
- ../supplement/model-proof.tex: 逐位模型分割与最小值。

- [Recovered construction restrictions](../supplement/quadratic-blocks/README.md): BHR-001–007.
- [QMOA7 fixed complete-frequency Butson certificate](../supplement/qmoa7-fixed-frequency/README.md): BHR-008.

- [Index 20 theorem and reconstructed proof](index20.md).
- Recovered q=27 full row-difference proof: ../verification/index12-q27/.
- [Kernel decompositions, classifications and proofs](../classification/README.md).
