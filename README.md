# Sigma70Pred
# Introduction
Sigma70Pred is developed for predicting, desiging and scanning sigma70 promoters. More information on sigma70 promoter is available from its web server http://webs.iiitd.edu.in/raghava/sigma70pred . This page provide information about standalone version of Sigma70Pred. Please read/cite Sigma70Pred paper for complete information including algorithm behind Sigma70Pred.

Models: In this program, one model has been incorporated for predicting sigma70 promoters. The model is trained on nucleotide sequence classified as sigma70 promoter and non-promoter.

Modules/Jobs: This program implement three modules (job types); i) Predict: for prediction of sigma70 promoter, ii) Design: for generating all possible nucleotide sequences, and computing sigma70 promoter potential (score) iii) Scan: for creating all possible overlapping sequences of length 81, and computing sigma70 promoter potential (score) of these overlapping sequences.

Minimum USAGE: Minimum usage is "python sigma70pred.py -i example_seq.fa" where example_seq.fa is a input fasta file. This will predict sequence in fasta formati as promoter or non-promoter. It will use other parameters by default. It will save output in "outfile.csv" in CSV (comma seperated variables).

Full Usage: Following is complete list of all options, you may get these options by "python sigma70pred.py -h" 

sigma70pred.py [-h] -i INPUT [-o OUTPUT] [-j {1,2,3}] [-t THRESHOLD]
                      [-p PATH]

Please provide following arguments

optional arguments:
  -h, --help            show this help message and exit
  -i INPUT, --input INPUT
                        Input: Nucleotide sequence in FASTA format
  -o OUTPUT, --output OUTPUT
                        Output: File for saving results by default outfile.csv
  -j {1,2,3}, --job {1,2,3}
                        Job Type: 1:predict, 2:design and 3:scan, by default 1
                        (predict)
  -t THRESHOLD, --threshold THRESHOLD
                        Threshold: Value between 0 to 1 by default 0.34
  -p PATH, --path PATH  Path: Please provide the path of python which has all
                        libraries installed

Input File: It allow users to provide input in FASTA format (standard) and ii) Simple Format. Please note in case of predict and design module, length of sequence should be equal to 81, if more than 81, program will take first 81 residues, and if less than 81, a dummy variable 'A' will be added to make the length of 81. In case of scan module, minimum length of sequence should be greater than 81, see example_seq.fa.

Output File: Program will save result in CSV format, in case user do not provide output file name, it will be stored in outfile.csv.

Threshold: User should provide threshold between 0 and 1, please note score is propotional to the sigma70 promoter potential of sequence.


Sigma70Pred Package Files
=======================
It contantain following files, brief descript of these files given below

INSTALLATION  	: Installations instructions

LICENSE       	: License information

README.md     	: This file provide information about this package

prog            : This folder contains all the required scripts

sigma70pred.py 	: Main python program 

outfile.csv	: Example output file in csv format for job 1, i.e. Predict

example_seq.fa	: Example file contain peptide sequenaces in FASTA format

