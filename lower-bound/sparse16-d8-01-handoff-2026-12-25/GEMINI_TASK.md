# 下界16步第三批：D8-01 冻结25种非中心作用

此前 diag24 的两个实际 Q 已完成原沙盒37,365,312目标流式中心检查，零命中。本任务不重跑原70、diag24，也不删除任何旧原始见证。独立目录编译，projection-mode.txt=d8，冻结25个Q（角色3=23、角色0=2），仅负责该批16步完整角翼作用。D8允许对内换位与整对交换；强相位与弱像集共同过滤，精确核对48角翼及72槽物理作用。不要擅自合并不同陪集或换样。

## 第0步：环境、固定输入、真实对照
```
echo SANDBOX_OK; uname -m; g++ --version; python3 --version; free -h; df -h .
sha256sum -c SHA256SUMS
g++ -O3 -std=c++20 -fopenmp sparse16_grouped.cpp -o sparse16
mkdir -p check
./sparse16 8 2 23 check all 1 64 65 46 47 1 0 >local-check.log 2>local-check.err
python3 verify_sparse_stream.py --logs local-check.log --matches check/partial16-64-65-46-47-h1-0-matches.tsv --arange 64 65 --brange 46 47 --counts-only --json-output local-check.json
```
参照 check-verify.log：A=79,854,660，B=69,759,468，A_ROWS=2,002,459，B_ROWS=436，pairs=48，target=0，control=18。行序可不同、完整计数与回放必须相同。不要编译-DNDEBUG或Python -O。check不是全量。

## 第1步：完整双分片（至少5.5GiB可用RAM，16GiB可用磁盘）
```
mkdir -p run0 run1
./sparse16 8 2 29 run0 filter 8 0 96 0 96 2 0 >run0-filter.log 2>run0-filter.err
./sparse16 8 2 29 run0 spill 8 0 96 0 96 2 0 >run0-spill.log 2>run0-spill.err
cat run0-filter.log run0-spill.log >run0.log
./sparse16 8 2 29 run1 filter 8 0 96 0 96 2 1 >run1-filter.log 2>run1-filter.err
./sparse16 8 2 29 run1 spill 8 0 96 0 96 2 1 >run1-spill.log 2>run1-spill.err
cat run1-filter.log run1-spill.log >run1.log
```
每侧总正规轨道代表7,494,853,374，A/B SELECTED跨片加总等于该数。24B新格式；高位片按弱键、16磁盘子片按强键；A.done/B.done仅恢复本次同配置。留存原始matches与日志、核对SHA后才可清理A/B临时二进制。若超内存磁盘预算或4.5亿ROWS限制，不冒充FULL，记录真实断点；必要时从头改4片lg28并核完全部4片，不混用原2片的日志。

## 第2步：防止再产出数百份ZIP
先根据实际两片TOTAL target计数决定是否需要去重。命中量小（例如不超过100,000行）时直接用完整模式输出精确去重规范72槽作用：
```
python3 verify_sparse_stream.py --logs run0.log run1.log --matches run0/partial16-0-96-0-96-h2-0-matches.tsv run1/partial16-0-96-0-96-h2-1-matches.tsv --hashparts 2 --output verified16-effects.tsv --json-output verify-summary.json >VERIFY.log
```
命中量大时同一命令加 --counts-only，仍流式逐条独立72槽物理回放、正规形、冻结Q、角色及DP分片总量校验，输出每Q、每角色、每片计数和原始解压SHA，明确未计算去重作用总数。支持gzip输入。如果raw文件很大，先无损gzip并验证解压SHA一致；原始gzip保留在沙盒。不要将数百万条拆成数百份ZIP，不要用抽样冒充全量；暂只返回小报告及可重复生成脚本、少量抽样、完整哈希清单，等待针对实际Q的中心拼接任务。

## 第3步：交付
交付严格<5MiB的ZIP；应包含冻结源码输入、真实完整日志、已完成片的.done、VERIFY.log、verify-summary.json、MANIFEST.tsv、原始/压缩哈希及环境时间峰值RSS、SHA256SUMS、复现说明。小规模命中另交全部原始见证与verified16-effects.tsv；大规模按上述留存。独立空目录解包自检；有任何LIMIT/缺失如实写。FULL代表该冻结25角翼作用的计算完整，不代表中心拼接或36步下界。
