#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path


INTERPRETATION_ROOT = Path(
    "/faststorage/project/MomaDiagnosticSamples-KGA/BACKUP/interpretation"
)
INTERPRETATION_ROOT_FALLBACK = Path(
    "/faststorage/project/MomaDiagnosticSamples-KGA/BACKUP/KGA/extra_samples/interpretation"
)


def find_sample_path(sample_id: str, ext: str) -> tuple[str, Path | None]:
    for root in (INTERPRETATION_ROOT, INTERPRETATION_ROOT_FALLBACK):
        base = root / sample_id
        for major in ("2", "1"):
            for version_dir in sorted(
                [path for path in base.glob(f"v{major}.*") if path.is_dir()]
            ):
                matches = sorted(version_dir.glob(f"*/{sample_id}*{ext}"))
                if matches:
                    return version_dir.name, matches[0].resolve()
    return "MISSING", None


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Resolve a sample ID to the first matching absolute VCF path."
    )
    parser.add_argument("sample_id", help="Sample ID to look up")
    parser.add_argument(
        "--ext",
        default=".vcf.gz",
        help="File suffix to match, for example '.vcf.gz', '.bam', or '.cram'",
    )
    parser.add_argument(
        "--with-version",
        action="store_true",
        help="Print the matched version directory along with the path",
    )
    args = parser.parse_args()

    version, path = find_sample_path(args.sample_id, args.ext)
    if path is None:
        raise SystemExit(f"{args.sample_id}\tMISSING")

    if args.with_version:
        print(f"{args.sample_id}\t{version}\t{path}")
    else:
        print(path)


if __name__ == "__main__":
    main()
