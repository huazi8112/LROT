# Check and rebuild a repository snapshot

Run the commands from the repository root with Python 3.10.11. The checks use the standard library, read local files and leave the input data unchanged.

## Check a clean checkout

```bash
python -B tools/verify_repository_package.py
python -B tools/verify_inputs.py --dataset go --data-root .
```

The first command verifies the file inventory, the numerical source binding, selected resource hashes, the 30 ordered pairs in File S2 and local documentation links. The second checks the bundled ontology and annotation inputs. The [data guide](../data/README.md) describes the separate raw inputs required by individual experiments.

## Rebuild an exact directory

[RELEASE_FILES.txt](../RELEASE_FILES.txt) lists the distributed files, including the list itself. [MANIFEST.sha256](../MANIFEST.sha256) and [MANIFEST_size.txt](../MANIFEST_size.txt) cover those entries. The two manifests sit alongside the listed files. The repository's [.gitattributes](../.gitattributes) preserves line endings and binary bytes.

To create a new directory from the list, choose a destination outside the repository that does not already exist.

```bash
python -B tools/build_release.py --output ../lrot-export
python -B ../lrot-export/tools/verify_manifest.py --strict
```

A strict check reports additional files, including run outputs and Python caches. Keep environments, raw tissue data and new outputs outside the checkout. When a checksum differs, compare the file with the intended source before updating any manifest. The [verification guide](release_readiness.md) describes the evidence for numerical results.

## 中文说明

在仓库根目录运行前两条命令，可以检查文件清单、源码绑定、随包资源和文档链接。严格检查还会报告清单之外的文件。请将环境、原始组织数据与运行输出保存在仓库外。仅在需要独立副本时使用构建命令，并指定一个尚不存在的外部目录。
