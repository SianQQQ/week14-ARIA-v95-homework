#!/usr/bin/env python3
"""Verify the Week 14 GEE environment."""

import sys


PROJECT_ID = "white-gate-489512-r8"


def main() -> int:
    try:
        import ee
        import geemap  # noqa: F401
    except ImportError as exc:
        print(f"Import failed: {exc}", file=sys.stderr)
        print("Install missing packages with: pip install earthengine-api geemap", file=sys.stderr)
        return 1

    try:
        ee.Initialize(project=PROJECT_ID)
        point = ee.Geometry.Point([121.5, 24.1])
        elevation = (
            ee.Image("USGS/SRTMGL1_003")
            .sample(point, 30)
            .first()
            .get("elevation")
            .getInfo()
        )
    except Exception as exc:
        print(f"GEE check failed: {exc}", file=sys.stderr)
        print("If authentication expired, run: earthengine authenticate", file=sys.stderr)
        return 1

    print(f"GEE connected — elevation: {elevation} m")
    print("Week 14 pre-lab environment ready.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
