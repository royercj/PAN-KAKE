#!/usr/bin/env python3

import argparse, os, re, sys
import pandas as pd

def parse_args(args=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("INFILE", type=str)
    parser.add_argument("OUTFILE", type=str)
    return parser.parse_args(args)

def parse_results(infile, outfile):
    #READ IN INFILE   
    dfi=pd.read_csv(infile, sep='\t', header=0)
    
    #CORE
    cdfrcs=dfi.loc[dfi['type']=='CORE'].agg(outfile=('readCount','sum')).rename(columns={'readCount':'CORE-readCount-SUM'})
    cdfrcm=dfi.loc[dfi['type']=='CORE'].agg(outfile=('readCount','mean')).rename(columns={'readCount':'CORE-readCount-AVG'})
    cdftcs=dfi.loc[dfi['type']=='CORE'].agg(outfile=('Template_Coverage','sum')).rename(columns={'Template_Coverage':'CORE-Template_Coverage-SUM'})
    cdftcm=dfi.loc[dfi['type']=='CORE'].agg(outfile=('Template_Coverage','mean')).rename(columns={'Template_Coverage':'CORE-Template_Coverage-AVG'})
    cdfds=dfi.loc[dfi['type']=='CORE'].agg(outfile=('Depth','sum')).rename(columns={'Depth':'CORE-Depth-SUM'})
    cdfdm=dfi.loc[dfi['type']=='CORE'].agg(outfile=('Depth','mean')).rename(columns={'Depth':'CORE-Depth-AVG'})
    cdf=pd.concat([cdfrcs, cdfrcm, cdftcs, cdftcm, cdfds, cdfdm],axis=1,join='outer').reset_index().rename(columns={'index':'File'})
    
    #NONCORE
    ndfrcs=dfi.loc[dfi['type']=='NONCORE'].agg(outfile=('readCount','sum')).rename(columns={'readCount':'NONCORE-readCount-SUM'})
    ndfrcm=dfi.loc[dfi['type']=='NONCORE'].agg(outfile=('readCount','mean')).rename(columns={'readCount':'NONCORE-readCount-AVG'})
    ndftcs=dfi.loc[dfi['type']=='NONCORE'].agg(outfile=('Template_Coverage','sum')).rename(columns={'Template_Coverage':'NONCORE-Template_Coverage-SUM'})
    ndftcm=dfi.loc[dfi['type']=='NONCORE'].agg(outfile=('Template_Coverage','mean')).rename(columns={'Template_Coverage':'NONCORE-Template_Coverage-AVG'})
    ndfds=dfi.loc[dfi['type']=='NONCORE'].agg(outfile=('Depth','sum')).rename(columns={'Depth':'NONCORE-Depth-SUM'})
    ndfdm=dfi.loc[dfi['type']=='NONCORE'].agg(outfile=('Depth','mean')).rename(columns={'Depth':'NONCORE-Depth-AVG'})
    ndf=pd.concat([ndfrcs, ndfrcm, ndftcs, ndftcm, ndfds, ndfdm],axis=1,join='outer').reset_index().rename(columns={'index':'File'})
    
    #RARE
    rdfrcs=dfi.loc[dfi['type']=='RARE'].agg(outfile=('readCount','sum')).rename(columns={'readCount':'RARE-readCount-SUM'})
    rdfrcm=dfi.loc[dfi['type']=='RARE'].agg(outfile=('readCount','mean')).rename(columns={'readCount':'RARE-readCount-AVG'})
    rdftcs=dfi.loc[dfi['type']=='RARE'].agg(outfile=('Template_Coverage','sum')).rename(columns={'Template_Coverage':'RARE-Template_Coverage-SUM'})
    rdftcm=dfi.loc[dfi['type']=='RARE'].agg(outfile=('Template_Coverage','mean')).rename(columns={'Template_Coverage':'RARE-Template_Coverage-AVG'})
    rdfds=dfi.loc[dfi['type']=='RARE'].agg(outfile=('Depth','sum')).rename(columns={'Depth':'RARE-Depth-SUM'})
    rdfdm=dfi.loc[dfi['type']=='RARE'].agg(outfile=('Depth','mean')).rename(columns={'Depth':'RARE-Depth-AVG'})
    rdf=pd.concat([rdfrcs, rdfrcm, rdftcs, rdftcm, rdfds, rdfdm],axis=1,join='outer').reset_index().rename(columns={'index':'File'})
    
    
    mdf=pd.merge(cdf, ndf, on='File', how='left')
    mdf=pd.merge(mdf, rdf, on='File', how='left')
    
    #FAMILY SUMMARY- deduplicated
    fcdf=dfi[['group','type']].copy()
    fcdf=fcdf.drop_duplicates()
    cf=len(fcdf[fcdf['type'] == 'CORE'])
    nf=len(fcdf[fcdf['type'] == 'NONCORE'])
    rf=len(fcdf[fcdf['type'] == 'RARE'])    
    famsum={'CORE-FAM-COUNT': [cf], 'CORE-FAM-AVG-PAN':[cf/9368], 'NONCORE-FAM-COUNT': [nf],'NONCORE-FAM-AVG-PAN':[nf/9368], 'RARE-FAM-COUNT': [rf],'RARE-FAM-AVG-PAN':[rf/9368]}
    fdf=pd.DataFrame(famsum)
    
    
    df=pd.concat([mdf, fdf],axis=1,join='outer')#.reset_index().rename(columns={'index':'File'})
    df=df.replace('outfile', outfile)
    return df
    

def main(args=None):
    args = parse_args(args)
    #basename = os.path.basename(args.InputFile).replace("-READS.tsv", "")
    out=parse_results(args.INFILE, args.OUTFILE)
    out.to_csv(args.OUTFILE+"-KMA-SUMMARY-ALL.tsv", sep='\t', header=True, index=False)

if __name__=='__main__':
    sys.exit(main())    