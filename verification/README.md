# Verification

V5 附件原样保留在 `V4_preserved/` 和 `V5_new/`。原说明见 [V5-certificate-notes.md](V5-certificate-notes.md)。Python 3.10+，NumPy/SymPy；断言开启，不用 -O。C++17 独立核验。日志来自 V5，本轮未全部重跑。BH 通过 GH 全域行差与非平凡特征映射严格验证。

## Restored historical certificates
- `python verification/quadratic-blocks/BH156_checks.py` and `python verification/quadratic-blocks/BH156_pair_check.py`: finite auxiliary tables only.
- GH32 full expansion (optional heavy): in a temporary working directory run the absolute paths to `full32.py` and compiled `allrows.cpp` from V4_preserved/GH32; these build/check binary matrix files mat71 and mat89 in the working directory. The files can be deleted thereafter. Do not use optimized Python with assertions disabled.
- In supplement/qmoa7-fixed-frequency, original v8 code, data and logs are preserved. Run its `sh run.sh` only in a temporary copy; it is a heavy computer-assisted restricted model certificate, not a general GH/BH existence test.

## v0.1.2 additions
- `python verification/index12-q27/check_all.py` regenerates and compares both 324-order certificates.
- `python verification/index20/BH20q_verify.py` verifies all 9,487 finite-field sign sections and analytic coefficient sums; proof in proofs/index20.md.
- For classification, run the original programs in classification/BH27 and classification/OneSide; exact logs from this audit are in classification/.
