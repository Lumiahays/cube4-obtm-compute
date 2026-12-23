# 四阶 OBTM 16步候选作用精确计算任务

本包自包含，不需要3.45GB距离表，不需要私有仓。目标：对冻结的70个完整角翼排列（sparse16-q.tsv）枚举所有**恰16步**的正规OBTM词的S3轨道代表，输出所有实际命中路径及完整72槽作用。70个输入是上游严格必要条件的其中一组，不是整个16步全集；命中也不代表可在35步内到达完整目标。禁止以无命中抽样、LIMIT或未扫完当作证明。

## 0. 新会话开启实际沙盒与输入自检

请先实际启用Python/C++代码执行沙盒，不要只在文字中模拟。执行：
```
echo SANDBOX_OK; uname -m; g++ --version; python3 --version
free -h; df -h .
sha256sum -c SHA256SUMS
g++ -O3 -std=c++20 -fopenmp sparse16_handoff.cpp -o sparse16
```
保留断言，不加-DNDEBUG。路径字母为27个固定参照角OBTM转法，完全由relations.cpp等自包含生成；不以单内层转动增加步集。程序保存准确完整作用，免费正参照旋转与S3共轭归约的数学口径已冻结。S3中的非正对称只用于共轭词集合归约，不当作免费物理镜像。

## 1. 16步短对照（必须真跑）

在独立临时目录运行两块对应的已知正对照（内存约64MiB主过滤器）：
```
mkdir -p check
./sparse16 8 2 22 check all 1 64 65 46 47 2 0 >check0.log 2>check0.err
./sparse16 8 2 22 check all 1 64 65 46 47 2 1 >check1.log 2>check1.err
python3 verify_sparse_run.py --logs check0.log check1.log --matches check/partial16-64-65-46-47-h2-0-matches.tsv check/partial16-64-65-46-47-h2-1-matches.tsv --arange 64 65 --brange 46 47 --hashparts 2 --output check-effects.tsv
```
应获得A=79,854,660；B=69,759,468；两哈希片精确配对合计179，目标0，正对照18。与hashpartial16-verify.log核对。仅此短对照通过不是全层证明。

## 2. 完整16步：70目标同一个两对轨道陪集

推荐在可用RAM >=5.5GiB、可用磁盘 >=12GiB时按**两个互斥哈希片**执行，各自4GiB Bloom主表。根据沙盒实际CPU数设线程数（示例2核）。若可用RAM>=9GiB，也可用单片参数30、1、0；切勿混合不同分片定义。每片A/B任务范围均必须 [0,96) 全量，A、B正规轨道代表数各7,494,853,374。哈希片只选择自己的投影键，同时仍要生成全量词并核对查询账本。

```
mkdir -p run0 run1
./sparse16 8 2 29 run0 filter 8 0 96 0 96 2 0 >run0-filter.log 2>run0-filter.err
./sparse16 8 2 29 run0 spill 8 0 96 0 96 2 0 >run0-spill.log 2>run0-spill.err
cat run0-filter.log run0-spill.log >run0.log
# 核对A.done和B.done、16个SHARD行以及TOTAL成功后，保留日志和matches.tsv。
./sparse16 8 2 29 run1 filter 8 0 96 0 96 2 1 >run1-filter.log 2>run1-filter.err
./sparse16 8 2 29 run1 spill 8 0 96 0 96 2 1 >run1-spill.log 2>run1-spill.err
cat run1-filter.log run1-spill.log >run1.log
python3 verify_sparse_run.py --logs run0.log run1.log --matches run0/partial16-0-96-0-96-h2-0-matches.tsv run1/partial16-0-96-0-96-h2-1-matches.tsv --hashparts 2 --output verified16-effects.tsv >VERIFY.log
```

上述filter完成A.done后可直接重启spill，不需要重建B8主过滤器；spill完成B.done后，若局部join中断，可独立以同参数mode=join恢复；最终日志仅拼接完整成功的BUILD、FILTER、BSPILL和16个SHARD，不重复叠入失败join的前几片。保留原始失败日志以示实测。单片候选A或B超过4.5亿条会输出LIMIT（不能当PASS），磁盘不足同理。应停止并报告已完成区间；必要时重启为4个互斥哈希片（lg=28, hashparts=4, hashid=0..3），必须从头采用同一分片定义。可在某片确认完毕、保留其原始matches、日志、SHA256与账本之后，清理该片临时A/B二进制，避免两片磁盘总量叠加。不要删除审计产物。

程序设计：以12翼槽的四个三元轨道两两分组，固定目标属于同一等变轨道陪集；并加入两组6元正规轨道的实际像集，取公共S3共轭最小投影。Bloom只过滤，随后两侧经相同投影键分片，精确核对全部48角翼排列与六种相对共轭，并回放完整72槽。完整扫描没有假阴性；哈希碰撞只能产生额外候选。这里不证明中心颜色完成，也不要将70目标组误称为整个16步分支。

## 3. 交付与自检
- 若只完成一个哈希片，使用同一验证器传该片的日志和matches，设置--hashparts 2 --partial-hash-ok，明确标为PARTIAL；给出实际全量A/B查询数、SELECTED、候选条数、实际pair/target/control数、耗时、峰值RSS、磁盘。不要填写未运行结果。若LIMIT，请给精确最先未完成阶段。
- 两片都全过后，运行verify_sparse_run.py独立DP核对全部96任务、两片SELECTED不重不漏、分片数和候选数守恒及全部目标和正对照路径独立物理回放。只要有目标命中，输出全量真实效果见证，供主线继续中心颜色拼接。
- 生成只含源码必要补丁、冻结输入、完整日志（包括失败）、run0/run1的matches.tsv、VERIFY.log、verified16-effects.tsv、SUMMARY.md及SHA256SUMS的交付ZIP；不包含巨大的临时A/B二进制、可执行文件。若压缩后超过5MiB，按行固定区间分成<5MiB的见证分包另附清单、行数与SHA256；不要用抽样代替全部路径。
- 解压到新的空目录，实际运行sha256sum -c SHA256SUMS；给出最终ZIP大小、SHA256、每份分包哈希，并明确目标70组是已扫全还是PARTIAL。先给结果再建议下一步，不擅自换冻结目标。
