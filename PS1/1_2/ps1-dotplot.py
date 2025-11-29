#%%
#!/usr/bin/env python

####
# 6.047/6.878 - Problem Set 1 - string hashing/dotplots
#
# INSTRUCTIONS FOR USE:
# call program as follows:
#  ./ps1-dotplot.py <FASTA 1> <FASTA 2> <PLOTFILE>
#     e.g. ./ps1-dotplot.py human-hoxa-region.fa mouse-hoxa-region.fa dotplot.jpg
#
# Make sure the ps1-dotplot.py is marked as executable:
#     chmod +x ps1-dotplot.py
# or in windows with:
#     python ps1-dotplot.py human-hoxa-region.fa mouse-hoxa-region.fa dotplot.jpg
# once you have put python in your path
#
#
# GNUPLOT
# Gnuplot is used to generate plots for this program.  It is a common plotting
# program installed on most unix systems.  To use gnuplot on athena do the
# following:
#
# athena% add gnu
#
# To test that it works do this:
#
# athena% gnuplot
# gnuplot> plot cos(x)
#
# you should then see a cosine plot appear.
#
# Note: plotting.py and util.py must be in the same directory as this script.
# These files contain the code for generating plots.  You should not
# worry about understanding any of the code contained within these files.
# Much of it is copied from another project and is unrelated.
#



import sys, random
import plotting
import matplotlib.pyplot as plt


def readSeq(filename):
    """reads in a FASTA sequence"""

    stream = open(filename)
    seq = []

    for line in stream:
        if line.startswith(">"):
            continue
        seq.append(line.rstrip())

    return "".join(seq)


def quality(hits):
    """determines the quality of a list of hits"""

    slope1 = 1.0e6 / (825000 - 48000)
    slope2 = 1.0e6 / (914000 - 141000)
    offset1 = 0 - slope1*48000
    offset2 = 0 - slope2*141000

    goodhits = []

    for hit in hits:
        upper = slope1 * hit[0] + offset1
        lower = slope2 * hit[0] + offset2

        if lower < hit[1] < upper:
            goodhits.append(hit)

    return goodhits


def makeDotplot(filename, hits):
    """generate a dotplot from a list of hits
       filename may end in the following file extensions:
         *.ps, *.png, *.jpg
    """
    x, y = zip(* hits)

    slope1 = 1.0e6 / (825000 - 48000)
    slope2 = 1.0e6 / (914000 - 141000)
    offset1 = 0 - slope1*48000
    offset2 = 0 - slope2*141000

    hits2 = quality(hits)
    print("%.5f%% hits on diagonal" % (100 * len(hits2) / float(len(hits))))

    # create plot
    p = plotting.Gnuplot()
    p.enableOutput(False)
    p.plot(x, y, xlab="sequence 2", ylab="sequence 1")
    p.plotfunc(lambda x: slope1 * x + offset1, 0, 1e6, 1e5)
    p.plotfunc(lambda x: slope2 * x + offset2, 0, 1e6, 1e5)

    # set plot labels
    p.set(xmin=0, xmax=1e6, ymin=0, ymax=1e6)
    p.set(main="dotplot (%d hits, %.5f%% hits on diagonal)" %
          (len(hits), 100 * len(hits2) / float(len(hits))))
    p.enableOutput(True)

    # output plot
    p.save(filename)

    return p

def makeDotplot2(filename, hits, BACKWARDS=False):
    """generate a dotplot from a list of hits
       filename may end in the following file extensions:
         *.ps, *.png, *.jpg
    """
    x, y = zip(* hits)

    slope1 = 1.0e6 / (825000 - 48000)
    slope2 = 1.0e6 / (914000 - 141000)
    offset1 = 0 - slope1*48000
    offset2 = 0 - slope2*141000

    hits2 = quality(hits)
    print("%.5f%% hits on diagonal" % (100 * len(hits2) / float(len(hits))))

    plt.scatter(x, y, color='blue', s=1)
    plt.xlabel("sequence 2")
    plt.ylabel("sequence 1")
    plt.xlim(0, 1e6)
    plt.ylim(0, 1e6)
    plt.title("dotplot (%d hits, %.5f%% hits on diagonal)" %
            (len(hits), 100 * len(hits2) / float(len(hits))))
    
    if not BACKWARDS:
        plt.plot([0, 1e6], [offset1, -slope1*1e6 + offset1], color='red')
        plt.plot([0, 1e6], [offset2, -slope2*1e6 + offset2], color='red')
    plt.savefig(filename)
    

def main():

    # NOTE to WINDOWS users:
    #   If you do not want to use the command line, comment out the command line
    #   parsing code and hard-code the input filenames.
    #
    # For example, use the following:
    # file1 = "human-hoxa-region.fa"
    # file2 = "mouse-hoxa-region.fa"
    # plotfile = "dotplot.jpg"

    # parse command-line arguments
    if len(sys.argv) < 4:
        print("you should call program as:  ")
        print("   python ps1-dotplot.py <FASTA 1> <FASTA 2> <PLOT FILE>")
        print("   PLOT FILE may be *.ps, *.png, *.jpg")
        
        file1 = "human-hoxa-region.fa"
        file2 = "mouse-hoxa-region.fa"
        plotfile = "dotplot.jpg"
        #sys.exit(1)
    else:
        file1 = sys.argv[1]
        file2 = sys.argv[2]
        plotfile = sys.argv[3]



    # read sequences
    print("reading sequences")
    seq1 = readSeq(file1)
    seq2 = readSeq(file2)
    
    BACKWARDS = True
    if BACKWARDS:
        seq1 = seq1[::-1]
        print("reversed seq1")
    
    # length of hash key
    kmerlen = 60
    skiplen = 2 # 1 if non-skipping
    ERRORLESS = True
    
    if ERRORLESS:

        # hash table for finding hits
        lookup = {}

        # store sequence hashes in hash table
        print("hashing seq1...")
        for i in range(0, len(seq1) - kmerlen + 1, skiplen):
            key = seq1[i:i+kmerlen]
            lookup.setdefault(key, []).append(i)

        # look up hashes in hash table
        print("hashing seq2...")
        hits = []
        
        for i in range(len(seq2) - kmerlen + 1):
            key = seq2[i:i+kmerlen]

            # store hits to hits list
            for hit in lookup.get(key, []):
                hits.append((i, hit))
    
    
    if not ERRORLESS:
        lmerlen = 6
        lmererr = 2
        
        hits = []
        for i in range(len(seq1) - kmerlen + 1):
            if i % 100000 == 0:
                print("at position %d of %d in seq1" % (i, len(seq1)))
            for j in range(len(seq2) - kmerlen + 1):
                #if j % 100000 == 0:
                #    print("at position %d of %d in seq2" % (j, len(seq2)))
                
                # assume match until error threshold exceeded
                match_failed = False
                for k in range(0, kmerlen, 6):
                    err = 0
                    for l in range(k, min(k+lmerlen, kmerlen)):
                        if seq1[i+l] != seq2[j+l]:
                            err += 1
                            if err > lmererr:
                                match_failed = True
                                break
                    if match_failed:
                        break
                
                if not match_failed:
                    hits.append((i,j))
            print(len(hits))



    #
    # hits should be a list of tuples
    # [(index1_in_seq2, index1_in_seq1),
    #  (index2_in_seq2, index2_in_seq1),
    #  ...]
    #

    print("%d hits found" % len(hits))
    print("making plot...")
    p = makeDotplot2(plotfile, hits, BACKWARDS)


main()

# %%
# %%
