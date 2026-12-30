#!/usr/bin/env python3
"""Reproduce the final vector artwork and 600-dpi exports for Figure 07."""
from vector_finalize import finish
if __name__ == "__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--source');p.add_argument('--out');a=p.parse_args()
    finish('Figure_07',a.source,a.out)
