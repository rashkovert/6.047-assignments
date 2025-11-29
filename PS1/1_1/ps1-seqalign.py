#!/usr/bin/env python

import sys
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import seaborn as sns



base_idx = { 'A' : 0, 'G' : 1, 'C' : 2, 'T' : 3 }
PTR_NONE, PTR_GAP1, PTR_GAP2, PTR_BASE = 0, 1, 2, 3
Strings = ['init', '>', 'v', '>v']

def seqalignDP(seq1,seq2,subst_matrix,gap_pen):
	"""return the score of the optimal Needleman-Wunsch alignment for seq1 and seq2
	   Note: gap_pen should be positive (it is subtracted)
	"""
	F = [[0 for j in range(len(seq2)+1)] for i in range(len(seq1)+1)]
	TB = [[PTR_NONE for j in range(len(seq2)+1)] for i in range(len(seq1)+1)]

	# initialize dynamic programming table for Needleman-Wunsch alignment (Durbin p.20)
	for i in range(1,len(seq1)+1):
		F[i][0] = 0 - i*gap_pen
		TB[i][0] = PTR_GAP2 # indicates a gap in seq2
	for j in range(1,len(seq2)+1):
		F[0][j] = 0 - j*gap_pen
		TB[0][j] = PTR_GAP1 # indicates a gap in seq1

	# YOUR CODE HERE
	# Fill in the dynamic programming tables F and TB, starting at [1][1]
	# Hints: The first row and first column of the table F[i][0] and F[0][j] are dummies
	#        (see for illustration Durbin p.21, Figure 2.5, but be careful what you
	#         think of as rows and what you think of as columns)
	#        Hence, the bases corresponding to F[i][j] are actually seq1[i-1] and seq2[j-1].
	#        Use the dictionary base_idx to convert from the character to an index to
	#         look up entries of the substitution matrix.
	#        To get started, you can complete and run the algorithm filling in only F,
	#         and then figure out how to do TB.
 
 
	for i in range(1, len(seq1)+1):
		for j in range(1, len(seq2)+1):
         
			approaches = [
       			F[i-1][j-1] + subst_matrix[base_idx[seq1[i-1]]][base_idx[seq2[j-1]]],
                F[i][j-1] - gap_pen,
                F[i-1][j-1] - gap_pen]
			F[i][j] = max(approaches)
   
			TB[i][j] = [PTR_BASE, PTR_GAP1, PTR_GAP2][approaches.index(max(approaches))]

	return F[len(seq1)][len(seq2)], F, TB

def traceback(seq1,seq2,TB):
	s1 = ""
	s2 = ""

	i = len(seq1)
	j = len(seq2)
 
	trace = []

	while TB[i][j] != PTR_NONE:
		trace.append((i,j))
		if TB[i][j] == PTR_BASE:
			s1 = seq1[i-1] + s1
			s2 = seq2[j-1] + s2
			i=i-1
			j=j-1
		elif TB[i][j] == PTR_GAP1:
			s1 = '-' + s1
			s2 = seq2[j-1] + s2
			j=j-1
		elif TB[i][j] == PTR_GAP2:
			s1 = seq1[i-1] + s1
			s2 = '-' + s2
			i=i-1
		else: assert False

	return s1,s2, trace

def readSeq(filename):
    """reads in a FASTA sequence"""

    stream = open(filename)
    seq = []

    for line in stream:
        if line.startswith(">"):
            continue
        seq.append(line.rstrip())

    return "".join(seq)



def visualize(F, TB, seq1, seq2, trace):
	#j_end = len(seq2)
	#endcol = [row[-1] for row in F]
	#i_end = endcol.index(max(endcol)) +1 # +1 because of the initial dummy row/column
 
	F = pd.DataFrame(F, columns=[['NA'] + list(seq2)], index=[['NA'] + list(seq1)])
	F.to_csv('F_matrix.csv', index=False, header=False)
	
	TB_str = pd.DataFrame([[Strings[num] for num in row] for row in TB], 
                   columns=[['NA'] + list(seq2)], index=[['NA'] + list(seq1)])
	pd.DataFrame(TB).to_csv('TB_matrix.csv', index=False, header=False)
 
	BOTH = False
	if BOTH:
    	
		fig, axes = plt.subplots(1, 2, figsize=(10, 4))
		sns.heatmap(
			TB, 
			annot=TB_str,          # show the original strings
			fmt="",                # no formatting needed for strings
			cmap="viridis",        # color map
			cbar=False             # hide colorbar if you want
		)
		axes[1].set_title("Traceback")

	else:
		fig, ax = plt.subplots(1, 1, figsize=(5, 4))

		sns.heatmap(F, annot=True, fmt="d", cmap="viridis")
		ax.set_title("Score matrix with traceback \n(Needleman-Wunsch algorithm)")
	
		for (i,j) in reversed(trace):
			ax.add_patch(Rectangle(
				(j, i), 1, 1, fill=False, edgecolor='red', linewidth=2
			))
			#axes[1].add_patch(Rectangle(
			#	(j, i), 1, 1, fill=False, edgecolor='red', linewidth=2
			#))

	plt.tight_layout()
	plt.show()
 
 

S = [
	# A  G   C   T
	[3, -1, -2, -2], # A
	[-1, 3, -2, -2], # G
	[-2, -2, 3, -1], # C
	[-2, -2, -1, 3]  # T
	]
gap_pen = 4

S_dist = [[E-3 for E in L] for L in S]
gap_pen_dist = 4+3

DIST = False

def main():
	
	PLOT = False
	# parse commandline
	if len(sys.argv) < 3:
		print("Using default strings (did not call program as: python ps1-seqalign.py <FASTA 1> <FASTA 2>)")
		seq1 = "AAACTAAGTACT"
		seq2 = "CTAATTACTCA"
  
		PLOT = True
	else:
		file1 = sys.argv[1]
		file2 = sys.argv[2]

		seq1 = readSeq(file1)
		seq2 = readSeq(file2)


	if not DIST:
		score, F, TB = seqalignDP(seq1,seq2,S,gap_pen)
	else:
		score, F, TB = seqalignDP(seq1,seq2,S_dist,gap_pen_dist)
		score = -score

	print(score, file=sys.stderr)

	s1, s2, trace = traceback(seq1,seq2,TB)
	print(s1)
	print(s2)
 
	if PLOT:
		visualize(F, TB, seq1, seq2, trace)


if __name__ == "__main__":
	main()

