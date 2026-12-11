# 移动探针换箱合成工况（fixtures/mobile）

全部为合成工程工况，不对应真实载具或人员数据。

| 文件 | 作用 |
| --- | --- |
| `boxchange.therm` | C++ 热模型场景：48×24 网格（dx=dy=2.5 mm），西缓冲层 `buffer`（格 0–5）、核心 `core`（格 6–41）、东缓冲层（格 42–47）；三个阶段 `warm`[0,10]、`handoff`[10,20]、`rest`[20,30]。真实换位时刻 `t=20 s` 恰为 `handoff` 段末。固定探针 `ref-buf=(2,12)`、`ref-core=(24,12)` 与移动记录器 `rec1` 的两个锚点重合。 |
| `boxchange.mobile` | 旧材料 `MOBILE 1`：两个班组登记换位时刻 `alpha=18.6`、`beta=21.4`（区间横跨段末 20）；11 个实际采样时刻（2.0–22.5 s）的读数。s01–s06 带 `side old` 独立位置证明；s07–s10 为 `among old core` 且落在班组区间内（暂缓）；s11 在区间之后，可由区间共识归到 core。观测温度由独立参考生成。 |
| `boxchange.locations` | 事后定位补料 `LOCATIONS 1`：确认换位时刻 `move rec1 20`，并对 s07–s11 逐条给出已定位网格。 |
| `boxchange-ref.survey` | 旧格式 `SURVEY 1`：两个独立固定探针在三个段末的参考温度与 0.15 K 允许误差，供 `compare`/`certify`/`verify-cert` 使用。 |

## 独立参考与 0.1 K 核对

观测值由 `../../tools/reference_mobile.py` 生成：纯 Python 标准库实现的 cell-centered 有限体积参考，在 C++ 场景 2 倍加密网格（96×48）上以独立 RK4（dt≤0.005 s）积分，并把加密格平均回每个粗探针格。重新生成：

```sh
python3 -I tools/reference_mobile.py generate   # 约 1–2 分钟，确定性输出
python3 -I tools/reference_mobile.py probe     # 只打印参考温度
```

C++ 侧 `tests/mobile.cpp` 内另有一套独立加密 RK4 参考，在每个实际采样时点与项目 `Integrator::sample_points` 核对；定位已确定时最大温差约 0.02 K（上限 0.1 K）。端到端链路见 `../../tools/mobile_flow.sh`，由 `tools/accept.sh`（普通构建）与 `tools/accept-asan.sh`（ASan 构建）调用。
