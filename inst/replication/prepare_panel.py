"""Create the 180-month analysis panel with factors, RF and 100 excess returns."""
from decimal import Decimal
from pathlib import Path
import csv
from download_data import START, END, fetch

def read(path):
    with path.open(encoding='ascii',newline='') as f:
        rows=csv.reader(f)
        fields=next(rows)
        return fields[1:],{row[0]:[Decimal(v) for v in row[1:]] for row in rows if row and START<=int(row[0])<=END}

def prepare(folder):
    fetch(folder)
    labels,portfolios=read(folder/'100_Portfolios_10x10.csv')
    factors,ff=read(folder/'F-F_Research_Data_5_Factors_2x3.csv')
    assert len(labels)==len(set(labels))==100 and factors==['Mkt-RF','SMB','HML','RMW','CMA','RF']
    assert list(portfolios)==list(ff) and len(ff)==180
    output=folder/'Alpha_monthly_panel_200907_202406.csv'
    with output.open('w',newline='',encoding='ascii') as file:
        write=csv.writer(file,lineterminator='\n')
        write.writerow(['Date']+factors+['Excess_'+k.replace(' ','_') for k in labels])
        for t,row in portfolios.items():
            rf=ff[t][-1]
            write.writerow([t]+[format(x,'.2f') for x in ff[t]]+[format(r-rf,'.4f') for r in row])
    return output

if __name__=='__main__':
    print(prepare(Path(__file__).resolve().parent/'data'))
