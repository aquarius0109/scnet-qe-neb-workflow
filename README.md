# SCNet QE NEB 计算工作流

基于 Quantum ESPRESSO 的 NEB（Nudged Elastic Band）计算完整指南，适用于国家超算并行科技平台（SCNet）各集群。

## 内容概览

- **端点验证** — 晶胞一致性、原子数检查、迁移距离校验
- **输入文件生成** — SUPERCARD 格式，含原子碰撞检测
- **多集群提交** — 集群1-3 的 SLURM 模板
- **SCF 收敛排错** — Davidson 振荡、Cholesky 崩溃、cdiaghg 错误解决方案
- **跨集群迁移** — 集群间作业与数据转移
- **后处理** — 能量曲线绘制与势垒提取

## 快速上手

1. 验证 IS/FS 端点结构（附录 A2）
2. 使用 SUPERCARD 格式生成 `neb.in`（附录 B）
3. 运行原子碰撞检测（附录 A4）
4. 选择对应集群的 SLURM 模板提交作业（附录 C）
5. 监控作业运行，排查 SCF 收敛问题（附录 D）

## 测试环境

| 集群 | QE 版本 | 状态 |
|------|---------|------|
| 集群1 (cancon) | QE 7.0-intel2021 | ✅ 已验证 |
| 集群2 (eshell111) | QE 6.8-intelmpi-2017 | ✅ 已验证 |
| 集群3 (qdeshell) | QE 6.8-intelmpi-2017 | ✅ 已验证 |

## 许可证

Apache License 2.0
