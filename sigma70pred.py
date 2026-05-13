##############################################################################
# Sigma70Pred is developed for predicting, desigining and scanning sigma70  #
# promoters. It is developed by Prof G. P. S. Raghava's group. Please #
# cite: Sigma70Pred
# ############################################################################
import os
import pickle
import numpy as np
import pandas as pd
import sys
import csv
import re
import glob
import time
from time import sleep
from tqdm import tqdm
import argparse
import warnings
warnings.filterwarnings('ignore')


parser = argparse.ArgumentParser(description='Please provide following arguments')
## Read Arguments from command
parser.add_argument("-i", "--input", type=str, required=True, help="Input: Nucleotide sequence in FASTA format")
parser.add_argument("-o", "--output",type=str, help="Output: File for saving results by default outfile.csv")
parser.add_argument("-j", "--job",type=int, choices = [1,2,3], help="Job Type: 1:predict, 2:design and 3:scan, by default 1 (predict)")
parser.add_argument("-t","--threshold", type=float, help="Threshold: Value between 0 to 1 by default 0.34")
parser.add_argument("-p", "--path",type=str, help="Path: Please provide the path of python which has all libraries installed")
args = parser.parse_args()

def readseq_pred(file):
    with open(file) as f:
        records = f.read()
    records = records.split('>')[1:]
    seqid = []
    seq = []
    for fasta in records:
        array = fasta.split('\n')
        name, sequence = array[0].split()[0], re.sub('[^ATGCU-]', '', ''.join(array[1:]).upper())
        seqid.append('>'+name)
        seq.append(sequence)
    if len(seqid) == 0:
        f=open(file,"r")
        data1 = f.readlines()
        for each in data1:
            seq.append(each.replace('\n',''))
        for i in range (1,len(seq)+1):
            seqid.append(">Seq_"+str(i))
    final_df = pd.concat([pd.DataFrame(seqid),pd.DataFrame(seq)], axis=1)
    final_df.columns = ['ID','Seq']
    for i in range(0,len(final_df)):
        if len(final_df.Seq[i]) < 81:
            ll = 81-len(final_df.Seq[i])
            final_df.Seq[i] = final_df.Seq[i]+'A'*ll
        elif len(final_df.Seq[i]) > 81:
            final_df.Seq[i] = final_df.Seq[i][0:81]
        else:
            final_df.Seq[i] = final_df.Seq[i]
    return final_df
def readseq_scan(file):
    with open(file) as f:
        records = f.read()
    records = records.split('>')[1:]
    seqid = []
    seq = []
    for fasta in records:
        array = fasta.split('\n')
        name, sequence = array[0].split()[0], re.sub('[^ATGCU-]', '', ''.join(array[1:]).upper())
        seqid.append('>'+name)
        seq.append(sequence)
    if len(seqid) == 0:
        f=open(file,"r")
        data1 = f.readlines()
        for each in data1:
            seq.append(each.replace('\n',''))
        for i in range (1,len(seq)+1):
            seqid.append(">Seq_"+str(i))
    final_df = pd.concat([pd.DataFrame(seqid),pd.DataFrame(seq)], axis=1)
    final_df.columns = ['ID','Seq']
    for i in range(0,len(final_df)):
        if len(final_df.Seq[i]) < 81:
            ll = 81-len(final_df.Seq[i])
            final_df.Seq[i] = final_df.Seq[i]+'A'*ll
        else:
            final_df.Seq[i] = final_df.Seq[i]
    return final_df
def seq_pattern(file):
    df1 = file
    aa = []
    win_len = 81
    for i in df1.Seq:
        aa_seq = i.upper()
        seq_pat=[]
        for i1 in range(0, (len(aa_seq) + 1 - win_len)):
            i2 = i1 + int(win_len)
            seq_pat += [aa_seq[i1:i2]]
        aa.append(seq_pat)
    return aa
def scanner(file1,file2):
    df1 = readseq_scan(file1)
    bb = seq_pattern(df1)
    flat = [x for sublist in bb for x in sublist]
    df2 = pd.DataFrame(flat)
    cc = []
    dd = []
    ee = []
    for i in range(0,len(df1)):
        cc.append(len(df1.Seq[i]))
        if len(df1.Seq[i]) <= 81:
            dd.append(1)
        else:
            dd.append(abs(81-len(df1.Seq[i]))+1)
    df1['length'] = cc
    df1['Extra'] = dd
    for i in range(0,len(df1)):
        for j in range(0,df1.Extra[i]):
            ee.append(df1.ID[i])
    df3 = pd.concat([pd.DataFrame(ee),df2],axis=1)
    df3.to_csv(file2, index=None, header=False, sep="\n")
def seq_mutants(file):
    std = list("ATGC")
    df1 = file
    zz = []
    for i in df1.Seq:
        aa_seq = i.upper()
        mut_seq=[]
        for pos in range(0,len(aa_seq)):
            for aa in std:
                mut_seq += [aa_seq[:pos] + aa + aa_seq[pos+1:]]
        zz.append(mut_seq)
    return zz
def designer(file1,file2):
    df1 = readseq_pred(file1)
    bb = seq_mutants(df1)
    flat = [x for sublist in bb for x in sublist]
    df2 = pd.DataFrame(flat)
    ee = []
    for i in range(0,len(df1)):
        for j in range(0,324):
            ee.append(df1.ID[i])
    df3 = pd.concat([pd.DataFrame(ee),df2],axis=1)
    df3.to_csv(file2, index=None, header=False, sep="\n")


print('##############################################################################')
print('# This program Sigma70Pred is developed for predicting, desigining and scanning  #')
print('# sigma70 promoters, developed by Prof G. P. S. Raghava group. #')
print('# ############################################################################')


#variables to hold input and output files
inFile= args.input

# Output file

if args.output == None:
     outFile= "outfile.csv"
else:
     outFile = args.output

if args.threshold == None:
        threshold = 0.34
else:
        threshold= float(args.threshold)

# Job Type
if args.job == None:
        Job = int(1)
else:
        Job = int(args.job)

# Python Path
if args.path == None:
        ppath = 'python3'
else:
        ppath = args.path


print('Summary of Parameters:')
print('Input File: ',inFile,'; Threshold: ', threshold,'; Job Type: ',Job)
print('Output File: ',outFile,)

path_test=inFile
path_output=outFile

"""Calling composition py files"""
#======================= Prediction Module start from here =====================
if Job == 1:
    print('==== Initiating the process of Prediction: please wait ...')
    s70 = readseq_pred(path_test)
    s70.to_csv('sigma70.txt', index=None, header=False, sep="\n")
if Job ==2:
    print('==== Initiating the process of Scan: please wait ...')
    scanner(path_test,'sigma70.txt')
if Job ==3:
    print('==== Initiating the process of Design: please wait ...')
    designer(path_test,'sigma70.txt') 

os.system(ppath +" prog/DACC.py -i sigma70.txt -p all -o dacc_out.csv ")
os.system(ppath +" prog/DCC.py -i sigma70.txt -p all -o dcc_out.csv ")
os.system(ppath +" prog/DDON.py -i sigma70.txt -o ddon_out.csv ")
os.system(ppath +" prog/MAC.py -i sigma70.txt -p all -o mac_out.csv ")
os.system(ppath +" prog/NMBAC.py -i sigma70.txt -p all -o nmbac_out.csv ")
os.system(ppath +" prog/pcpsetnc.py -i sigma70.txt -p all -o pcptnc_out.csv ")

list_of_col_names=[]
for i in range(0,1598):
  col="f"+""+str(i)
  list_of_col_names.append(col)

#creating the first dataframe for initial columns (features)
df_first=pd.DataFrame(columns=list_of_col_names)

dict_base={'A':0,'T':1,'G':2,'C':3}
dimers_list=[]
dimers_dict={}
str1="ACGT"
pos=0
for i in range(len(str1)):
  for j in range(len(str1)):
    dimers_list.append(str1[i]+""+str1[j])
    dimers_dict[str1[i]+""+str1[j]]=pos
    pos+=1

# Formation of trimers

list_of_tri=[]
dict_pos_tri={}
pos=0
for i in range(len(str1)):
  for j in range(len(str1)):
    for k in range(len(str1)):
      tri=str1[i]+""+str1[j]+""+str1[k]
      list_of_tri.append(tri)
      dict_pos_tri[tri]=pos
      pos+=1

# Function to make dataframe
fp=open("prog/dict_pstnp","rb")
final_dict1=pickle.load(fp)
fp.close()

def dimer_wg(nuc):
  dim=[0 for i in range(16)]
  for i in range(len(nuc)-1):
    dim1=nuc[i]+""+nuc[i+1]
    pos=dimers_dict[dim1]
    dim[pos]+=1
  return dim

def trimer_wg(nuc):
  tri=[0 for i in range(64)]
  for i in range(len(nuc)-2):
    tri1=nuc[i]+""+nuc[i+1]+""+nuc[i+2]
    pos=dict_pos_tri[tri1]
    tri[pos]+=1
  return tri

def dimer_gap(nuc,g):
  dim=[0 for i in range(16)]
  for i in range(len(nuc)-(g+1)):
    dim1=nuc[i]+""+nuc[i+g+1]
    pos=dimers_dict[dim1]
    dim[pos]+=1
  return dim

def trimer_rgap(nuc,g):
  tri=[0 for i in range(64)]
  for i in range(len(nuc)-(g+2)):
    tri1=nuc[i]+""+nuc[i+1]+""+nuc[i+g+2]
    pos=dict_pos_tri[tri1]
    tri[pos]+=1
  return tri

def trimer_lgap(nuc,g):
  tri=[0 for i in range(64)]
  for i in range(len(nuc)-(g+2)):
    tri1=nuc[i]+""+nuc[i+g+1]+""+nuc[i+g+2]
    pos=dict_pos_tri[tri1]
    tri[pos]+=1
  return tri

def pattern(nuc,pattern):
  import re
  return len(re.findall(pattern, nuc))
  # return nuc.count(pattern)

def GC_skew(nuc):
  g=nuc.count('G')
  c=nuc.count('C')
  return (c-g)/(c+g)

def AT_skew(nuc):
  a=nuc.count('A')
  t=nuc.count('T')
  return (a-t)/(a+t)

def pstnp(seq):
  l1=[]
  for i in range(79):
    tri=seq[i]+""+seq[i+1]+""+seq[i+2]
    var=final_dict1[tri][i]
    l1.append(var)
  
  return l1

def eiip(seq):
  
  dict_val={'A': 0.1260,'C': 0.1335, 'G': 0.0806,'T': 0.1340}
  
  l1=[]
  dict2={}
  dict1={}
  for pat in list_of_tri:
    dict1[pat]=0
    dict2[pat]=0
  for i in range(79):
    var=seq[i]+""+seq[i+1]+""+seq[i+2]
    dict1[var]+=1
  for i in range(79):
    etemp=dict_val[seq[i]]+dict_val[seq[i+1]]+dict_val[seq[i+2]]

      #Newly Added
    var=seq[i]+""+seq[i+1]+""+seq[i+2]

    res=etemp*(dict1[var])/79
    dict2[var]=res
    
  for k in dict2:
    l1.append(dict2[k])
    
  return l1

def readseq(file):
    with open(file) as f:
        records = f.read()
    records = records.split('>')[1:]
    seqid = []
    seq = []
    for fasta in records:
        array = fasta.split('\n')
        name, sequence = array[0].split()[0], re.sub('[^ATGCU-]', '', ''.join(array[1:]).upper())
        seqid.append('>'+name)
        seq.append(sequence)
    if len(seqid) == 0:
        f=open(file,"r")
        data1 = f.readlines()
        for each in data1:
            seq.append(each.replace('\n',''))
        for i in range (1,len(seq)+1):
            seqid.append(">Seq_"+str(i))
    final_df = pd.concat([pd.DataFrame(seqid),pd.DataFrame(seq)], axis=1)
    final_df.columns = ['ID','Seq']
    list_of_seq_all = []
    list_of_seq_ids = []
    for i in range(0,len(final_df)):
        list_of_seq_all.append(final_df.Seq[i])
        list_of_seq_ids.append(final_df.ID[i])
    return list_of_seq_all,list_of_seq_ids
#creating dataframe for independent dataset
list_of_seq_all,list_of_seq_ids = readseq('sigma70.txt')
for i in range(len(list_of_seq_all)):
  list_to_add=[]
  nuc=str(list_of_seq_all[i])
  A_count=nuc.count('A')
  T_count=nuc.count('T')
  G_count=nuc.count('G')
  C_count=nuc.count('C')
  list_to_add.append(A_count)
  list_to_add.append(T_count)
  list_to_add.append(G_count)
  list_to_add.append(C_count)


  list_dim_wg=dimer_wg(nuc)
  list_trim_wg=trimer_wg(nuc)
  list_dimer_gap_1=dimer_gap(nuc,1)
  list_dimer_gap_2=dimer_gap(nuc,2)
  list_dimer_gap_3=dimer_gap(nuc,3)
  list_dimer_gap_4=dimer_gap(nuc,4)
  list_dimer_gap_5=dimer_gap(nuc,5)
  
  list_to_add=list_to_add + list_dim_wg + list_trim_wg + list_dimer_gap_1 + list_dimer_gap_2 + list_dimer_gap_3 + list_dimer_gap_4 + list_dimer_gap_5

  list_trimer_rgap1= trimer_rgap(nuc,1)
  list_trimer_rgap2= trimer_rgap(nuc,2)
  list_trimer_rgap3= trimer_rgap(nuc,3)
  list_trimer_rgap7= trimer_rgap(nuc,7)
  list_trimer_rgap8= trimer_rgap(nuc,8)
  list_trimer_rgap9= trimer_rgap(nuc,9)
  list_trimer_rgap10= trimer_rgap(nuc,10)
  list_trimer_rgap15= trimer_rgap(nuc,15)
  list_trimer_rgap16= trimer_rgap(nuc,16)
  list_trimer_rgap17= trimer_rgap(nuc,17)


  list_trimer_lgap1= trimer_lgap(nuc,1)
  list_trimer_lgap2= trimer_lgap(nuc,2)
  list_trimer_lgap3= trimer_lgap(nuc,3)
  list_trimer_lgap7= trimer_lgap(nuc,7)
  list_trimer_lgap8= trimer_lgap(nuc,8)
  list_trimer_lgap9= trimer_lgap(nuc,9)
  list_trimer_lgap10= trimer_lgap(nuc,10)
  list_trimer_lgap15= trimer_lgap(nuc,15)
  list_trimer_lgap16= trimer_lgap(nuc,16)
  list_trimer_lgap17= trimer_lgap(nuc,17)

  list_to_add+= list_trimer_rgap1 + list_trimer_rgap2 + list_trimer_rgap3 + list_trimer_rgap7 + list_trimer_rgap8 + list_trimer_rgap9 + list_trimer_rgap10 + list_trimer_rgap15 + list_trimer_rgap16 + list_trimer_rgap17 + list_trimer_lgap1 + list_trimer_lgap2 + list_trimer_lgap3 + list_trimer_lgap7 + list_trimer_lgap8 + list_trimer_lgap9+ list_trimer_lgap10 + list_trimer_lgap15 + list_trimer_lgap16 + list_trimer_lgap17

  pat1_count=pattern(nuc,"TTGAC")
  pat2_count=pattern(nuc,"TATAAT")
  pat3_count=pattern(nuc,"TTATAA")
  pat4_count=pattern(nuc,"TTGACA")
  pat5_count=pattern(nuc,"AACGAT")
  pat6_count=pattern(nuc,"ACAGTT")
  pat7_count=pattern(nuc,"AGGAGG")
  pat8_count=pattern(nuc,"TAAAAT")
  pat9_count=pattern(nuc,"TTGATT")

  count_gc_skew= GC_skew(nuc)
  count_at_skew= AT_skew(nuc)

  list_to_add.append(pat1_count)
  list_to_add.append(pat2_count)
  list_to_add.append(pat3_count)
  list_to_add.append(pat4_count)
  list_to_add.append(pat5_count)
  list_to_add.append(pat6_count)
  list_to_add.append(pat7_count)
  list_to_add.append(pat8_count)
  list_to_add.append(pat9_count)
  list_to_add.append(count_gc_skew)
  list_to_add.append(count_at_skew)

  list_new=pstnp(nuc)
  list_new2=eiip(nuc)

  list_to_add+=list_new+list_new2

  final_list=np.array(list_to_add)
  df_first.loc[i]=final_list

# df_first

#best features
fp=open("prog/best_feature_mlba_project","rb")
best_features_initial=pickle.load(fp)
fp.close()

features_list2=["f"+str(i) for i in best_features_initial if i< 1598]
# print(features_list2)

df_first=df_first[features_list2]
# df_first

dacc_final=pd.read_csv("dacc_out.csv")
# dacc_final

dacc_features=['DACC_1460', 'DACC_1556','DACC_1938','DACC_2013','DACC_2798','DACC_2795']
# dacc_features

dacc_final=dacc_final[dacc_features]
dacc_final=dacc_final.reset_index(drop=True)
# dacc_final

final_df=pd.concat([df_first,dacc_final],axis=1)
# final_df

dcc_final=pd.read_csv("dcc_out.csv")
dcc_final=dcc_final.reset_index(drop=True)
# dcc_final

dcc_features=['DCC_1384','DCC_1580','DCC_1862','DCC_1937','DCC_2135','DCC_2719','DCC_2722']
dcc_final=dcc_final[dcc_features]
# dcc_final

final_df=pd.concat([final_df,dcc_final],axis=1)
# final_df

ddon_final=pd.read_csv("ddon_out.csv")
ddon_final=ddon_final.reset_index(drop=True)
# ddon_final

ddon_final=ddon_final['DDON_G']
final_df=pd.concat([final_df,ddon_final],axis=1)
# final_df

mac_final=pd.read_csv("mac_out.csv")
mac_final=mac_final.reset_index(drop=True)
# mac_final

mac_final=mac_final['MAC_54']
final_df=pd.concat([final_df,mac_final],axis=1)
# final_df

nmbac_final=pd.read_csv("nmbac_out.csv")
nmbac_final=nmbac_final.reset_index(drop=True)
# nmbac_final

nmbac_final=nmbac_final[['NMBAC_47','NMBAC_64']]
final_df=pd.concat([final_df,nmbac_final],axis=1)
# final_df

pcp_final=pd.read_csv("pcptnc_out.csv")
pcp_final=pcp_final.reset_index(drop=True)
# pcp_final

pcp_final=pcp_final[['PC_PTNC_19','PC_PTNC_42','PC_PTNC_46']]
final_df=pd.concat([final_df,pcp_final],axis=1)
# final_df

from sklearn.preprocessing import MinMaxScaler

from sklearn.preprocessing import StandardScaler
from sklearn.preprocessing import MinMaxScaler
scaler = MinMaxScaler()
to_scale=final_df.values
scaled_vals= scaler.fit_transform(to_scale)
x_train = pd.DataFrame(scaled_vals)

x_train=pd.DataFrame(scaler.transform(final_df))

from sklearn.svm import SVC
from sklearn.metrics import matthews_corrcoef,accuracy_score

fp=open('prog/svc_model_sigma70','rb')
model=pickle.load(fp)
fp.close()
y_pred=model.predict_proba(x_train)
y_pred_fin=[]

#Assigning class using threshold
for i in y_pred:
  if(i[1]> threshold):
    y_pred_fin.append('Promoter')
  else:
    y_pred_fin.append('Non-Promoter')

#saving the output to to submission.csv
with open(outFile, 'w', newline='') as file:
    writer = csv.writer(file)
    writer.writerow(["ID","Sequence"," Probability Score", "Prediction"])

    i=0
    for val in y_pred:
        writer.writerow([list_of_seq_ids[i],list_of_seq_all[i],round(val[1],3),y_pred_fin[i]])
        i+=1
os.remove('sigma70.txt')
os.remove('dacc_out.csv')
os.remove('dcc_out.csv')
os.remove('ddon_out.csv')
os.remove('mac_out.csv')
os.remove('nmbac_out.csv')
os.remove('pcptnc_out.csv')

print('\n======= Thanks for using Sigma70Pred. Your results are stored in file :',outFile,' =====\n\n')
print('Please cite: Sigma70Pred\n')
print("Congratulations, The process is done!!!!!")
