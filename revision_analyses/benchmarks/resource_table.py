"""Recover the representative resource table from the three observation sheets in File S5."""
import argparse
import csv
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
S5 = HERE.parents[1]/'supplementary_files'


def read_records(workbook, sheet):
    iterator = workbook[sheet].iter_rows(min_row=8,min_col=2,values_only=True)
    header = list(next(iterator))
    return [dict(zip(header,row)) for row in iterator if row[0] is not None]


def unique(rows, **values):
    selected = [row for row in rows if all(row[k]==v for k,v in values.items())]
    if len(selected)!=1:
        raise ValueError(f'Expected one observation for {values!r}, found {len(selected)}')
    return selected[0]


def table(workbook):
    simulation = read_records(workbook,'Simulation resources')
    cortex = read_records(workbook,'Cortex resources')
    network = read_records(workbook,'STAligner resources')
    arms = {'FGW':'Soft FGW (γ = 0)','LROT':'LROT, full prior','PASTE':'PASTE (α = 0.1, KL)','PASTE2':'PASTE2 (α = 0.1, KL)'}
    result = [['Method','Simulation (s)','Simulation RSS (MiB)','DLPFC (s)','DLPFC RSS (MiB)']]
    for method in [*arms,'STAligner']:
        if method=='STAligner':
            s = unique(network,Dataset='Realistic simulation, seed 42')
            c = unique(network,Dataset='Br5292, 151507–151508')
            clock = 'Training time (s)'
        else:
            s = unique(simulation,Method=method,Seed=42)
            c = unique(cortex,**{'Source section':'151507','Target section':'151508','Method or arm':arms[method],'Call':1})
            clock = 'Wall time (s)'
        result.append(['Soft FGW' if method=='FGW' else method,
                       f'{s[clock]:.2f}',f"{s['Sampled peak RSS (bytes)']/2**20:,.0f}",
                       f'{c[clock]:.2f}',f"{c['Sampled peak RSS (bytes)']/2**20:,.0f}"])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workbook',type=Path,default=next(S5.glob('*S5*.xlsx')))
    parser.add_argument('--output',type=Path,help='Write a new CSV instead of printing it')
    args = parser.parse_args()
    from openpyxl import load_workbook
    book = load_workbook(args.workbook,read_only=True,data_only=True)
    try:
        result=table(book)
    finally:
        book.close()
    if args.output:
        with args.output.open('x',encoding='utf-8',newline='') as file:
            csv.writer(file).writerows(result)
    else:
        csv.writer(sys.stdout,lineterminator='\n').writerows(result)


if __name__=='__main__':
    main()
