from supplementary_finalize import finish
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--source');p.add_argument('--out');a=p.parse_args()
    finish('FigureS02',a.source,a.out)
