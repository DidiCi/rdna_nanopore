#!/usr/bin/env python3.8

import csv
import argparse

#####################   Main  ##########################################################################
if __name__ == "__main__":


	parser = argparse.ArgumentParser()
	parser.add_argument('--read_id_bam', nargs='+', type=str)
	parser.add_argument('--read_id_dnascent', type=str)

	args = parser.parse_args()

	data=[]
	
	for file_i in args.read_id_bam:
		with open(file_i) as f:
			reader = f.read() 
			data.extend(reader.split("\n"))
	with open(args.read_id_dnascent) as f:
		reader = f.read() 
		data.extend(reader.split("\n")) 


	data=[row for row in data if row != '']
	data_set=set(data)
	data=list(data_set)

	with open('listid_union.txt', 'w') as f:
		for line in data:
			f.write(f"{line}\n")
			
	f.close()
