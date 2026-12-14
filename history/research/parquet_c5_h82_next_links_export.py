"""Export the unresolved Z whole-word frontier in outward source-face orientation."""
from parquet_small_z_3355_cap_inputs import zrows, WORDS_SORT

def main():
    rows=sorted(zrows('parquet-small-z-3355-cap-frontier.json.gz'))
    print(len(WORDS_SORT))
    for w in WORDS_SORT: print(len(w),*w)
    print(len(rows))
    for a in rows:
        print(' '.join(' '.join(map(str,(len(fan),*fan))) for fan in a))
if __name__=='__main__': main()
