#!/usr/bin/env python3

import argparse, os, re, sys
import pandas as pd

def parse_args(args=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("RES", type=str)
    parser.add_argument("MAPSTAT", type=str)
    parser.add_argument("PANGENOME", type=str)
    parser.add_argument("THRESH", type=float)
    return parser.parse_args(args)

def parse_results(res, mapstat, pan, thresh):
    #read in res, split on $, reorder cols, drop qid < 99.5
    dfr=pd.read_csv(res, sep='\t', header=0)
    dfr[['group','sample']] = dfr['#Template'].str.split('$',expand=True)
    dfr=dfr.drop('#Template', axis=1)
    dfr.insert(0, 'group', dfr.pop('group'))
    dfr.insert(1, 'sample', dfr.pop('sample'))
    dfr=dfr[dfr.Query_Identity >= thresh]
    
    #print("DFR")
    #print(dfr.head())
    
    #read in mapstat, skip run info, split on $, reorder cols
    dfm=pd.read_csv(mapstat, sep='\t', skiprows=6, header=0)
    dfm[['group','sample']] = dfm['# refSequence'].str.split('$',expand=True)
    dfm=dfm.drop('# refSequence', axis=1)
    dfm.insert(0, 'group', dfm.pop('group'))
    dfm.insert(1, 'sample', dfm.pop('sample'))
    #print("DFM")
    #print(dfm.head(75))
    
    dfx=pd.merge(dfr, dfm, on=['group','sample'], how='left')
    
    #print("DFX")
    #print(dfx.head())
    
    #read pangenome, merge and add gene traits
    dfp=pd.read_csv(pan, sep='\t', header=0)
    df=pd.merge(dfx, dfp, how='left', on='group')
    df.fillna(value='NA', inplace=True)
    
        
    return df

    #df=pd.merge(dfr, dfm, on=['group','sample'], how='left')
    #df.fillna(value='NA', inplace=True)
    #return df
    

def main(args=None):
    args = parse_args(args)
    basename = os.path.basename(args.RES).replace(".res", "")
    thid=str((args.THRESH)) #.replace(".","")
    out=parse_results(args.RES, args.MAPSTAT, args.PANGENOME, args.THRESH)
    out.to_csv(basename+"-MERGED-qid"+thid+".tsv", sep='\t', header=True, index=False)

if __name__=='__main__':
    sys.exit(main())    



