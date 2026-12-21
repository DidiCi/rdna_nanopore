#!/usr/bin/env python3.8
if __name__ == "__main__":

	import argparse
	import pickle
	import pandas as pd

	parser = argparse.ArgumentParser()
	parser.add_argument('--input_dataframe', type=str)
	parser.add_argument('--input_file_readid', type=str)

	args = parser.parse_args()

	with open(args.input_file_readid) as f:
		reader = f.read() 
		list_id_union = reader.split("\n")

	with open(args.input_dataframe, 'rb') as f:
		reads_df_dnascent = pickle.load(f)

	reads_df_dnascent=reads_df_dnascent.loc[reads_df_dnascent['read_id'].isin(list_id_union)]
	reads_df_dnascent=reads_df_dnascent.explode(['x','y'], ignore_index=True)
	# Compress and save
	reads_df_dnascent.to_csv('dnascent_filtered_readid_union.tsv.gz', sep="\t", index=False, compression='gzip')
