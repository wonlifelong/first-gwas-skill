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

FAILURE = re.compile(r"\b(error|fatal|killed|failed|cancelled|timeout|oom|exception)\b|out of memory", re.I)
WARNING = re.compile(r"\bwarning\b", re.I)
EXPLICIT_WARNING = re.compile(r"^\s*warning\s*:", re.I)
PLINK_COMMAND = re.compile(r"\s*(?:\+\s*)?(?:\S*/)?plink(?:2)?(?:\.exe)?\s", re.I)


def scan_log(path, evidence_limit, command_limit=0):
    tail = deque(maxlen=8)
    errors = []
    warnings = []
    commands = []
    with path.open(encoding="utf-8-sig", errors="replace") as stream:
        for number, line in enumerate(stream, 1):
            item = dict(line=number, text=line.rstrip())
            tail.append(item)
            if FAILURE.search(line) and not EXPLICIT_WARNING.search(line):
                bucket = errors
            elif WARNING.search(line):
                bucket = warnings
            else:
                bucket = None
            if bucket is not None and len(bucket) < evidence_limit:
                bucket.append(dict(item, checks=[hint for pattern, hint in RULES
                                                if re.search(pattern, line, re.I)]))
            if len(commands) < command_limit and PLINK_COMMAND.match(line):
                commands.append(item)

    evidence = sorted((errors + warnings)[:evidence_limit], key=lambda item: item["line"])
    return dict(evidence=evidence, command_lines=commands, tail=list(tail))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("log", type=Path)
    args = p.parse_args()
    try:
        report = scan_log(args.log, evidence_limit=20)
        evidence = report["evidence"]
        print("匹配到的诊断行" if evidence else "日志末尾（需结合退出状态判断）")
        for item in evidence or report["tail"]:
            print(f'{item["line"]}: {item["text"]}')
            for hint in item.get("checks", []):
                print("  建议核对：" + hint)
    except (OSError, ValueError) as error:
        p.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
