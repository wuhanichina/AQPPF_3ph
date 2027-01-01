# AQPPF_3ph

本项目研究三相不平衡配电网中节点电压和支路功率的概率分布。现有 MATLAB 脚本使用 OpenDSS 计算三相潮流，拟合高斯混合模型，并比较随机变量二次型方法与蒙特卡洛模拟的结果。

[总体构想](01_IDEA/vision.md) · [首篇研究主线](01_IDEA/01_three_phase_ppf/story.md) · [待核对的判断](01_IDEA/01_three_phase_ppf/claims.md) · [证据索引](01_IDEA/evidence_map.md)

## 现有算例

| MATLAB 脚本 | 用途 |
| --- | --- |
| [AQPPF_3ph.m](AQPPF_3ph.m) | 默认运行 IEEE 13 节点系统，可通过 `caseName` 选择 IEEE 123 节点系统。分析支路功率、三相电压幅值、序电压和电压不平衡度。 |
| [AQPPF_3ph_123bus.m](AQPPF_3ph_123bus.m) | 独立运行 IEEE 123 节点算例，包含点估计法对比。 |

原脚本使用 Windows 的 OpenDSS COM 接口。运行前核对本机 `OpenDSSEngine.DSS` 注册状态以及脚本中 `dssFile` 所指的 IEEE13Nodeckt.dss 或 IEEE123Master.dss。两份脚本读取 `data/Load_Data.mat`，调用 `+tools/` 和 `gncs/` 中的函数。脚本启动时清空工作区并关闭图窗，请在独立 MATLAB 会话中从项目根目录选择一个入口。

现有输出沿用 `result/<caseName>/` 和 `cache/`。复算前保留已引用的结果和对应输入。新批次按论文、算例和运行编号区分，记录程序版本、数据版本、配置及实际求解状态。

## 模板版本

已同步 [project-template-lite 2027.01.01](https://github.com/wuhanichina/project-template-lite/commit/e1f02f6aca4af992ecf66ddee8c3482c040429e8)。临时 Git 工作区由创建者在任务完成、独有材料保存并核实远端提交后清理。 [归档工具](tools/README.md)和[多 AI 讨论](tools/discuss.md)按需使用。两个入口保留原脚本调用方式。

## 研究协作与复现

[角色分工](AGENTS.md#000102-协作)与[四种交接](tools/discuss.md#四种交接)适用于本项目现有研究流程。按本项目的技术路线运行，在新批次记录输入版本、运行环境、参数、状态和结果路径。[数值图](docs/plotting.md)保留绘图数据与生成代码。
