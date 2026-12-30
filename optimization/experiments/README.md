# 参数化实验

范围依据 [bounds.json](../constraints/bounds.json)。长度、定位、两端接口、SATA 封边和螺丝固定均由原 V5 CAD 内核决定。批次按 lhs、gp1、gp2、refine 命名。选择脚本读取已求解的 `metrics.json`，一个批次完成后才生成下一批。执行入口和环境见 [CFD_methodology.md](../../docs/CFD_methodology.md)。

[搜索历史](../../results/optimization/history.csv)每行对应一次实际求解，同一 design 后缀 _m 和 _f 分别为中、细网格。排序由穿卡质量流量及近似并列时的气动指标决定。材料体积仅留在测量列。
