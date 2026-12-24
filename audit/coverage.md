# Historical v0.1.0 coverage note (superseded)

**For current status see [2026-12-24 dated audit](coverage-2026-12-24.md).**

# Coverage and release gate

母本 V5 覆盖核查原文见 [v5-coverage.tex](v5-coverage.tex)，各门槛及模型审计见证明模块末尾。

1. q=3、7 的一般族特例明确记作已有；q=11 在两族重合，只计一次。
2. BH(756,3) 可由 BH(21,3) 与 BH(36,3) 张量积，不列为新 BH 参数；GH(756;EA(27)) 则另外检查。
3. 指标12剩余参数尚未全面排除其他构造。指标16/32/64只主张候选门槛改进，不主张最小域阶或整个范围首创。
4. 次指数有效界与定性渐近存在性分别记录。模型下界和最小值不进入一般不存在性表。
5. 复核原文定理、参数范围、群/相位条件以及直接与推论覆盖；标记与权属须经仓库维护者确认后再公开。
6. 本轮保存 V5 已有运行记录，不声称本轮重复运行所有证书，也不声称独立查新已穷尽。

**2026-12-24 second audit:** [current correction and coverage](coverage-round2-2026-12-24.md). Historical V5 and first-audit files remain as provenance, not active claims of q=27 exclusion.

**Final review (v0.1.3):** [final audit](final-audit-2026-12-24.md) and [per-result proof and coverage register](final-proof-review.csv) supersede earlier conflicting status labels.
