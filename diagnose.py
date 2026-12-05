"""Inspect a PLINK text log locally. Usage: python3 diagnose.py FILE.log"""
import argparse
import re
from collections import deque
from pathlib import Path

RULES = [
    (r"failed to open|cannot open|no such file", "对照日志中的输入路径与运行目录，检查文件名、权限和 PLINK 三件套是否齐全。"),
    (r"no phenotypes|phenotype.*missing|no valid phenotype", "核对 .fam 第六列、缺失值、FID/IID 对应关系，以及病例对照编码。"),
    (r"no variants|no .*snps remaining|all variants excluded", "比较前后两步的位点数量，检查染色体编码、筛选条件及位点清单。"),
    (r"no samples|no people|all .*removed", "检查样本筛选清单的 FID/IID 和缺失率阈值。"),
    (r"out of memory|cannot allocate|failed to allocate", "核对调度器的内存限制与作业实际用量。"),
    (r"unrecognized flag|unknown option", "核对日志首行的 PLINK 版本和该版本的命令参数。"),
]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("log", type=Path)
    args = p.parse_args()
    tail = deque(maxlen=8)
    issues = deque(maxlen=20)
    with args.log.open(errors="replace") as f:
        for n, line in enumerate(f, 1):
            item = (n, line.rstrip())
            tail.append(item)
            if re.search(r"error|warning|fatal|killed|failed|exception|cancelled|time limit|out of memory|oom", line, re.I):
                issues.append(item)
    print("匹配到的诊断行" if issues else "日志末尾（需结合退出状态判断）")
    for n, line in issues or tail:
        print(f"{n}: {line}")
        for pattern, hint in RULES:
            if re.search(pattern, line, re.I):
                print("  建议核对：" + hint)


if __name__ == "__main__":
    main()
