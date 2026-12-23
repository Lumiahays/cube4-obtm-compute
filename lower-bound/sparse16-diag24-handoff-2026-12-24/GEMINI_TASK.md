# 下界16步第二批：24种冻结角翼作用

这是新的独立计算任务，既不重复上一轮70作用，也不使用上一轮临时二进制。冻结24种Q均在相同两对轨道单交换的陪集。全量只负责16步角翼作用见证，不宣称中心颜色拼接、全局16闭合或36下界。

本版本新增三层筛选：低成本的三元轨道等变陪集及六元轨道像集；候选命中才计算完整六元轨道等变相位；反查使用两份Bloom过滤器，最终逐完整48槽角翼作用和实际72槽路径精确核验。两个高位哈希片按**弱指纹**分区；待精确匹配的磁盘16子片按强指纹分区。所有真匹配必同时满足两个不变量。输入projection-mode.txt必须保持diag，不随意改模式。旧A/B二进制格式16字节与新24字节格式不兼容，不复用旧检查点。

## 沙盒与自检

```
echo SANDBOX_OK; uname -m; g++ --version; python3 --version
free -h; df -h .
sha256sum -c SHA256SUMS
g++ -O3 -std=c++20 -fopenmp sparse16_grouped.cpp -o sparse16
mkdir -p check
./sparse16 8 2 23 check all 1 64 65 46 47 1 0 >check.log 2>check.err
python3 verify_sparse_run.py --logs check.log --matches check/partial16-64-65-46-47-h1-0-matches.tsv --arange 64 65 --brange 46 47 --output check-effects.tsv
```
不要加-DNDEBUG或Python -O；独立控制输出与包内diag16-verify.log核对（路径行顺序可不同，但计数相同且逐词回放必须全部通过）。A/B分别79,854,660/69,759,468。短对照不算全量。

## 全量双哈希片，适量设置线程

若可用RAM>=5.5GiB及磁盘>=16GiB，采用2片lg29、每片4GiB初筛主表。若磁盘不足可从头改为4片lg28，核验4片合并；不可中途混合哈希片定义，不可把部分片当全量。实际可用内存决定线程数，示例2核。
```
mkdir -p run0 run1
./sparse16 8 2 29 run0 filter 8 0 96 0 96 2 0 >run0-filter.log 2>run0-filter.err
./sparse16 8 2 29 run0 spill 8 0 96 0 96 2 0 >run0-spill.log 2>run0-spill.err
cat run0-filter.log run0-spill.log >run0.log
./sparse16 8 2 29 run1 filter 8 0 96 0 96 2 1 >run1-filter.log 2>run1-filter.err
./sparse16 8 2 29 run1 spill 8 0 96 0 96 2 1 >run1-spill.log 2>run1-spill.err
cat run1-filter.log run1-spill.log >run1.log
python3 verify_sparse_run.py --logs run0.log run1.log --matches run0/partial16-0-96-0-96-h2-0-matches.tsv run1/partial16-0-96-0-96-h2-1-matches.tsv --hashparts 2 --output verified16-effects.tsv >VERIFY.log
```
每片完整A/B各7,494,853,374个正规轨道代表，SELECTED的两片总和恰等于该数。A.done可跳过filter继续spill；B.done后可mode=join恢复精确回查；不要叠加重复SHARD日志。注意新格式24B/候选条，首先监控实际磁盘；若接近磁盘容量或4.5亿候选LIMIT，保留日志，必要时改4片重跑。确认某片完整、保存所有matches和日志并哈希核对后，可清理该片临时A/B文件，再跑下一片。

只完成一个哈希片时，用--hashparts 2 --partial-hash-ok加单片日志/见证独立核验，明确报告PARTIAL。若有真命中，返回全部路径与规范化72槽作用，我方另行检查中心颜色。若全部0命中，也只排除冻结24个Q，不能叫作36步证明。

完成后按上次方式打包源码、固定输入、全量日志、全部原始matches、去重规范化作用、VERIFY.log、SUMMARY.md、MANIFEST.tsv、SHA256SUMS。不要打包临时A/B.bin和编译产物。每份ZIP严格小于5MiB，解包至新目录逐项SHA校验，拼接原始见证后再校验行数和哈希。报告时间、峰值内存、实际磁盘和所有LIMIT；不凭想象填写结果，不擅自换样。
