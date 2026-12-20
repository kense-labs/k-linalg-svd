# k-linalg-svd

K1608 · 奇异值分解 · **v0.1.1** · K `>=0.8.5` · [MIT](LICENSE) · [生态目录](https://github.com/kense-labs/kense/tree/main/ecosystem)

通过对称 Gram 矩阵 A^T A 的循环 Jacobi 特征分解计算非负降序奇异值与条件数。

## 架构与安装

根门面 [`linalg_svd.k`](linalg_svd.k) 暴露公开类型与 API，核心实现隔离在 [`internal/`](internal/) 目录。

在消费项目运行以下命令安装并锁定兼容版本，随后在源码中 `import linalg_svd;`：

```sh
k add kense-labs/k-linalg-svd --version "^0.1.1"
k lock
k audit
```

## 本地验证与版本演进

[实现](linalg_svd.k) · [端到端测试](tests/e2e.k) · [形式化验证与反例](verification/README.md) · [变更日志](CHANGELOG.md)

```sh
k task ci
# 或分步执行：
k install --locked --offline
k test --locked --offline
k verify
k build --locked --offline
k publish --dry-run
```

验证域：矩阵维度与对角/一般矩阵组合共 32 组状态，验证奇异值平方和等于 Frobenius 范数平方。

[设计](DESIGN.md)、[接口草案](API.md)与[验收规划](ACCEPTANCE.md)保留立项约定；版本演进遵循 [SemVer 2.0.0](https://github.com/kense-labs/kense/blob/main/ecosystem/VERSIONING.md)。
