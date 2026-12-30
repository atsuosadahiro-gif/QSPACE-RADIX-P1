import csv,collections
def read(n,t):return list(csv.reader(open(f'QSPACE-RADIX-01-S{n}-{t}.csv')))[1:]
W=[tuple(map(int,r[:8]))for r in read(102,'robust')]
