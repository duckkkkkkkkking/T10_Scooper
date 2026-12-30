# 算例目录

每份算例由 `../scripts/plans.py` 生成 JSON。工作目录按 Slurm 作业在计算节点的临时盘上独立创建，原始 OpenFOAM 目录不入库。仓库根目录运行 `bash cfd/scripts/run.sh` 可按先导、基准、参数化搜索、复算和汇总的顺序执行。

已有环境时可只生成一组自定义算例，例如在登录节点用下列命令写计划和提交。CSV 曲线用首行标题、体积流量 CFM、压力 Pa，正向递增流量。示例文件只是假设曲线。

```sh
export CFD_STORE="$PWD/.cfd"
PYTHONPATH=cfd/scripts python3 - <<'PY'
from plans import save,base
save('custom',[('example',base('V5','m',gap=1,curve='cfd/fan_curves/hypothetical_160Pa.csv',
                               fan='custom160',power=1,openBC=True,relax=True,steps=760))])
PY
bash cfd/scripts/run.sh cases custom 32 8G
```

`$CFD_STORE/runs/example` 会保留摘要、检查日志、计算历史、轴向探针和中网格场采样。V6 必须额外传入 `params` 字典，示例见 `plans.py` 的 final 阶段。用新的算例名可以保留上一次计算的记录。
