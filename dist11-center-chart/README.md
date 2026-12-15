# 中心六划分词池 · Gemini 有界试跑

这个公开目录只包含本轮运行所需的代码、数值输入和验证表。结果范围为四阶 OBTM 的距离 11 分支，**未宣称 53 步全局闭合**。从 [本轮任务](GEMINI_TASK.md) 开始。[更正后的旧样本对照](REGRESSION.md)不计新增。

## 准备与运行

需要 Linux x86-64（BMI2）、C++20、Python 3、unzip 和 sha256sum，不要禁用断言。

- 从[公开 Proof Artifacts Release](https://github.com/AnanasClassic/4x4x4-obtm-54-research/releases/tag/proof-artifacts-v1)获取并按发布顺序拼接距离表。最终文件须为 3,451,246,063 字节；用下列哈希验签，勿重建或上传该大表。
- 路径用绝对路径。待处理结果放独立目录，不能覆盖上一轮。


```bash
TABLE=/absolute/path/to/all_distances.nibble
printf '%s  %s\n' c7dc31621c3b6b398bd223dd5cd768d11d510eafcab10375900309dbe4b771c2 "$TABLE" | sha256sum -c -
make prepare
python3 charts.py
python3 verify_suffix.py
python3 run_batch.py "$TABLE" --inputs smoke.txt --out smoke --seconds 110
python3 run_batch.py "$TABLE" --out results --seconds 600
```

`smoke.txt` 为旧证样本，只验证环境，严禁计入新增。测试输入见 [frozen12_meta.tsv](frozen12_meta.tsv)。冻结规则：从已有满组清单与第 15 分片的稀疏/中等清单排除旧证键；每档与奇偶先取 24 个分位点，查表后排除无可用单轴的输入。满组优先取不同分片的最早分位点，稀疏/中等取过滤后靠三分位的点。此名单不是全层代表样本。未公开完整旧证键表，只公开本次冻结的数值输入。

## 核验口径

转法编号与中心、翼块槽位取自 [TPR 固定版本](https://github.com/cs0x7f/TPR-4x4x4-Solver/tree/e432528210ddcc4fb75586a14163b172795caa9f)的循环表；物理词只用 36 个合法 OBTM 转法。免费末帧是整体正旋转；镜像仅作编号共轭。精确阶段入口和 16+20 衔接见[公开证明](https://github.com/AnanasClassic/4x4x4-obtm-54-research/blob/main/research/reports/LOCAL_D18_EXACT_RESULT.md)。

两臂都截取同一份首步均衡的种子词，禁用基于覆盖率的提前停词，从而避免两臂种子不同。词池分发对每个划分重新核对中心目标与翼置换，并在每条划分独立去重。`replay_paths.py` 用独立的中心/翼块循环和逐步回放比较两臂的种子，核对每次分发及物理末帧。它不替代完整匹配树；`solver.log` 保存实际核验结果。后缀表可独立重建，每个掩码有回放，详见 `verify_suffix.py`。六码来自八个中心槽上一个 3 维二元子空间的六个非零划分；`charts.py` 独立枚举恰有 210 种六划分图式。相同词只在同一真实支持组内分发，不跨组搬运。


## 实现更正

本目录的数值转法表是「源槽 → 目标槽」。中心位图查表构造器采用逆置换索引，因此载入时先取逆；翼置换直接按表复合。独立重放将两套存储表逐个与 TPR 循环比较，再逐步执行实际物理置换。早期试点的中心加载少了这次求逆，其性能数字及路径证书不作为本轮依据；中心六划分的几何分类不受影响。
