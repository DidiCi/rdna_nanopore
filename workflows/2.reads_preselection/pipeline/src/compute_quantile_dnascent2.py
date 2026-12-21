#!/usr/bin/env python3.8
# Helper functions are based on code provided by Jean-Michel Arbona.
import os
import pysam
import tqdm
import re
import time
import math
import sys
import pandas as pd
import numpy as np
from collections import defaultdict
from itertools import groupby
import pickle

def smooth(Y, X, sc):
    #return np.array(pd.Series(ser).rolling(sc, min_periods=1, center=True).mean())
    X_round=np.around(X/sc,decimals=0)*sc
    return pd.Series(Y).groupby(X_round).mean().to_numpy()

def find1(stro, ch):
  # 0.100 seconds for 1MB str
  npbuf = np.frombuffer(bytes(stro,'utf-8'), dtype=np.uint8) # Reinterpret str as a char buffer
  return np.where(npbuf == ord(ch))[0]

def convert_to_coordinate_old(seq,Ml,Mm,which="T"):
    #Ml base proba
    #Mm number of base to skip
    #print(sum(Mm),sum(np.array(list(seq))=="T"))
    #print(Mm)
    #print(seq)
    Mmc=Mm.copy()
    result = np.zeros((len(seq)))+np.nan
    n_which = 0
    for bi,s in enumerate(seq):
        if s == which:
            #print(bi,len(seq))
            if n_which>len(Mmc)-1:
                break
            skip = Mmc[n_which]
            if skip == 0:
                result[bi] = Ml[n_which]/255
                n_which += 1
            else:
                Mmc[n_which]-=1
    return result


def convert_to_coordinate(seq, Ml, Mm, which=u"T"):
    # Ml base proba
    # Mm number of base to skip
    # print(sum(Mm),sum(np.array(list(seq))=="T"))
    # print(Mm)
    # print(seq)
    assert (len(Ml) == len(Mm))
    Mm = Mm + 1
    result = np.zeros((len(seq))) + np.nan
    n_which = 0
    # print(Mmc)
    cum = np.cumsum(Mm)
    cum -= 1
    #print(cum, cum.dtype)
    # which = r
    # array_s = np.fromiter(seq,dtype=np.char)
    # array_s=np.array(list(seq), dtype=np.unicode)
    #pos = np.array([m.start() for m in re.finditer(which, seq)])
    pos = find1(seq,which)
    # shold not append
    if len(cum) != 0:
        if cum[-1] > len(pos) - 1:
            # truncate
            cum = cum[:np.argmax(cum > len(pos) - 1)]
            Ml = Ml[:len(cum)]
        # print(pos)

        result[pos[cum]] = np.array(Ml) / 255

    return result


def get_longest_low(v_mono):
    #print("Here")
    monov = smooth(v_mono, 1000)
    sum_b = np.nansum((smooth(v_mono, 100)) > 0.5)
    if np.isnan(sum_b) or (not sum_b > 30):
        return None,None
    selected = (monov > 0.015) & (monov < 0.35)
    found=False
    while np.sum(selected) > 1000:
        st = "".join([str(int(s)) for s in selected])
        sp = st.split("0")
        longest = np.argmax([len(ss) for ss in sp])

        def getl(ss):
            if ss == "":
                return 1
            else:
                return len(ss)

        start = int(sum([getl(ss) for ss in sp[:longest]]))
        end = int(start + len(sp[longest]))
        #print(start,end)
        if np.any(monov[start:end] > 0.1):
            found=True
            break
        else:
            selected[start:end] = 0
    if found:
        return start, end
    else:
        return None, None

def load_read_bam_asforkfit(bam,filter_b=0.5,n_b=5000,verbose=False,fill_nan=False,res=1,maxi=None,chs=None,tqdm_do=False):
    #print(bam)
    samfile = pysam.AlignmentFile(bam, "r")#,check_sq=False)

    Read ={}

    monitor = lambda x : x
    if tqdm_do:
        monitor = lambda x: tqdm.tqdm(x)
    for ir,read in monitor(enumerate(samfile)):
        if verbose:
            print(ir,read)
        #seq,Ml,Mm = read.get_forward_sequence(),read.get_tag("Ml"),[int(v) for v in read.get_tag("Mm")[:-1].split(",")[1:]]
        seq = read.get_forward_sequence()

        #print(Mm2)
        #print(len(Mm),len(Mm2))
        attr={}
        if read.is_reverse:
            attr["mapped_strand"] = "-"
        else:
            attr["mapped_strand"] = "+"


        attr["mapped_chrom"] = read.reference_name
        #attr["mapq"] = read.mapping_quality

        pos = read.get_reference_positions()
        attr["mapped_start"] = pos[0]
        attr["mapped_end"] = pos[-1]
        attr["seq"]=seq
        #print(read.reference_name, read.reference_id)
        if chs is not None and attr["mapped_chrom"] not in chs:
            continue
        try:
            Ml = read.get_tag("Ml")
        except:
            Ml = np.array([])
            # print(read.get_tag("Mm"))
            # Mm = [int(v) for v in read.get_tag("Mm")[:-1].split(",")[1:]]
            # print(Mm)
        Mm = np.fromstring(read.get_tag("Mm")[4:-1], dtype=int, sep=',')
        #print(Mm)
        val=convert_to_coordinate(seq,Ml,Mm)
        if fill_nan:
            val[np.isnan(val) & (np.array(list(seq)) == "T")] = 0

        if res != 1:
            val = smooth(val,np.arange(len(val)) + pos[0],res)
            val = np.array(val,dtype=np.float16)

        if attr["mapped_strand"] == "-":
            Nn = val[::-1]
        else:
            Nn = val

        if np.sum(np.array(Nn)>filter_b) >= n_b:
            Read[read.query_name] = [attr,Nn] #,get_longest_low(Nn)]

        if maxi is not None and ir >= maxi-1:
            break
        #break
    return Read    
    
def load_read_bam_noalign(bam,filter_b=0.5,n_b=5000,verbose=False,fill_nan=False,res=1,maxi=None,chs=None,tqdm_do=False):
    #print(bam)
    samfile = pysam.AlignmentFile(bam, "r",check_sq=False)

    Read ={}

    monitor = lambda x : x
    if tqdm_do:
        monitor = lambda x: tqdm.tqdm(x)
    for ir,read in monitor(enumerate(samfile)):
        if verbose:
            print(ir,read)
        #seq,Ml,Mm = read.get_forward_sequence(),read.get_tag("Ml"),[int(v) for v in read.get_tag("Mm")[:-1].split(",")[1:]]
        seq = read.get_forward_sequence()

        #print(Mm2)
        #print(len(Mm),len(Mm2))
        attr={}
        
        attr["seq"]=seq
        #print(read.reference_name, read.reference_id)
        #if chs is not None and attr["mapped_chrom"] not in chs:
        #    continue
        try:
            Ml = read.get_tag("Ml")
        except:
            Ml = np.array([])
            
            
        Mm = np.fromstring(read.get_tag("Mm")[4:-1], dtype=np.int, sep=',')
        #print(Mm)
        val=convert_to_coordinate(seq,Ml,Mm)
        if fill_nan:
            val[np.isnan(val) & (np.array(list(seq)) == "T")] = 0

        if res != 1:
            val = smooth(val,res)
            val = np.array(val,dtype=np.float16)

        #if attr["mapped_strand"] == "-":
        #    Nn = val[::-1]
        #else:
        #    Nn = val

        if np.sum(np.array(val)>filter_b) >= n_b:
            Read[read.query_name] = [attr,val] #,get_longest_low(Nn)]

        if maxi is not None and ir >= maxi-1:
            break
        #break
    return Read


#####################   Main  ##########################################################################
if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument('--in_folder', type=str)
    parser.add_argument('--res_step', type=float)
    parser.add_argument('--quant_thre', type=float)
    parser.add_argument('--num_points', type=float)
    parser.add_argument('--out_folder', type=str)

    args = parser.parse_args()
    
    #Create output folder if it does not exist
    os.makedirs(args.out_folder, exist_ok=True)

    #Parse data
    signals_dna_raw_all = pd.DataFrame({'read_id':[], 'x':[], 'y':[]})
    signals_dna_smooth_all = pd.DataFrame({'read_id':[], 'x':[], 'y':[]})

    for root, dirs, files in os.walk(args.in_folder):
        
        for count,file in enumerate(files):
            if(file.endswith(".tsv.gz")):
                    signals_dna = pd.read_csv(f'{args.in_folder}{file}',sep='\t')
                    signals_dna=signals_dna[signals_dna.chrom == 'chr10R'] # <--------------- chrom
                
                    if len(signals_dna)>0:

                        #Dataframe with raw signals to save
                        signals_dna_raw=signals_dna.groupby(['read_id','start','end','chrom','strand']).aggregate({'x':list,'y':lambda x: list(x)}).reset_index()

                        #Dataframe with smoothed signals to save
                        signals_dna_smooth=signals_dna
                        signals_dna_smooth["x"]=(np.round(signals_dna_smooth["x"]/args.res_step)*args.res_step)
                        signals_dna_smooth2=signals_dna_smooth.groupby(['read_id','start','end','chrom','strand','x']).y.mean().round(6).reset_index().groupby(['read_id','start','end','chrom','strand']).aggregate({'x':list,'y':lambda x: list(x)}).reset_index()    
                            
                        signals_dna_smooth_all=pd.concat([signals_dna_smooth_all, signals_dna_smooth2], ignore_index=True)
                        signals_dna_raw_all=pd.concat([signals_dna_raw_all, signals_dna_raw], ignore_index=True)


    signals_dna_smooth_all['Length'] = [(z-y)/args.res_step for y,z in zip(signals_dna_smooth_all.start.values,signals_dna_smooth_all.end.values)]
    signals_dna_smooth_all=signals_dna_smooth_all.rename(columns={"x": "x_4copies_nonorm"})
    signals_dna_smooth_all['x_4copies'] = [np.round((np.array(y))/args.res_step)*args.res_step for y in signals_dna_smooth_all.x_4copies_nonorm.values]
    signals_dna_smooth_all['x_singlecopy'] = [np.round(np.subtract(np.array(y) , np.floor(np.array(y)/44838)*44838)/args.res_step)*args.res_step for y in signals_dna_smooth_all.x_4copies_nonorm.values]
    signals_dna_smooth_all['Mean_values'] = [np.nanmean(x) for x in signals_dna_smooth_all.y.values]
    signals_dna_smooth_all['Std_values'] = [np.nanstd(x) for x in signals_dna_smooth_all.y.values]

    reads_df_select=signals_dna_smooth_all
    
    #Save raw dataframe 
    with open('dnascent_filtered_rdna_raw.pickle', 'wb') as f:
    	pickle.dump(signals_dna_raw_all, f)

    #Prepare dictionary with BrdU probability values
    values_tot_nonan=defaultdict(list)
    values_minus_nonan=defaultdict(list)
    values_plus_nonan=defaultdict(list)
    for num_fork in range(len(reads_df_select)):
        if reads_df_select.strand.values[num_fork]=="rev":
            for key, value in zip(reads_df_select.x_singlecopy.values[num_fork],reads_df_select.y.values[num_fork]):
                if not pd.isna(value):
                    values_minus_nonan[key].append(value)
                    values_tot_nonan[key].append(value)
        if reads_df_select.strand.values[num_fork]=="fwd":
            for key, value in zip(reads_df_select.x_singlecopy.values[num_fork],reads_df_select.y.values[num_fork]):
                if not pd.isna(value):
                    values_plus_nonan[key].append(value)
                    values_tot_nonan[key].append(value)


    #Calculate quantile for each position
    reference_level=np.zeros(44900)    
    for i in [*values_tot_nonan]:
        if values_tot_nonan[i]:
            reference_level[int(i)]=np.quantile(values_tot_nonan[i],args.quant_thre)
            
    with open('reference_level_'+ "_".join(file.split('_')[0:-1]) +'_dnascent_quantile'+str(args.quant_thre)+'.pickle', 'wb') as f:
    	pickle.dump(reference_level, f) 

    #I consider all the groups of consecutives points higher of the quantile threshold 
    # and I store the max length of points of these groups in an array
    values_higherref=[]
    maxconsecutive_higherref=[]
    for i in range(len(reads_df_select)):
        values_higherref.append(np.sum(reads_df_select.iloc[i].y>reference_level[reads_df_select.iloc[i].x_singlecopy.astype(int)]))
        lst=reads_df_select.iloc[i].y>reference_level[reads_df_select.iloc[i].x_singlecopy.astype(int)]
        if [(sum(1 for _ in g)) for k, g in groupby(lst) if k]:
            maxconsecutive_higherref.append(max([(sum(1 for _ in g)) for k, g in groupby(lst) if k]))
        else:
            maxconsecutive_higherref.append(np.nan)

    reads_df_select["threshold"]=values_higherref
    reads_df_select["group_threshold"]=maxconsecutive_higherref
    reads_df_select["rel_threshold"]=reads_df_select["threshold"]/reads_df_select["Length"]

    reads_thre_selected=reads_df_select[reads_df_select.group_threshold>args.num_points]

    list_id_ok=reads_thre_selected.read_id.values

    with open('listids_dnascent_'+ "_".join(file.split('_')[0:-1]) +'_quantile'+str(args.quant_thre)+'_points_'+str(args.num_points)+'.txt', 'w') as f:
        for line in list_id_ok:
            f.write(f"{line}\n")


