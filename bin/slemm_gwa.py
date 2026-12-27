#!/usr/bin/python3

# Jan 11, 2022: enabled the use of reliability
# Jan 13, 2022: corrected genotype centering
# Jan 26, 2022: reduced window size if it is > # of model SNPs on a chr
# Mar 10, 2022: renamed SSGP (ssgp) to SLEMM (slemm)
# May 26, 2022: forced window size to an even number if > # of model SNPs
# Jul 02, 2022: printed the last modified date
# Jul 30, 2022: improved the speed of associations
# Jul 31, 2022: added a header line in output
# Mar 02, 2023: made --maf/--mac behave like PLINK's
# Dec 26, 2026: tested variants in blocks to speed up associations; added --block
# Dec 26, 2026: replaced missing genotypes with the SNP mean

import pgenlib
import numpy as np
from scipy.special import chdtrc
from scipy import linalg
import sys
import os
import time

'''
Important info for PgenReader overhead:

For a SET of variants, continuous or not,
1) repeat read() and convert int8 into float32 2d-array
2) repeat read_dosages()
3) use read_list() and convert int8 2d-array to float32
3 is slightly faster than 1 and 2.
Using int8 is faster than using int32.

For a number of continous variants,
1) use read() and convert int8 into float32 1d-array
2) use read_dosages()
3) use read_range() convert int8 2d-array to float32
1 is faster than 2 and 3, per variant.
'''

def get_parser():
    from argparse import ArgumentParser, ArgumentDefaultsHelpFormatter
    parser = ArgumentParser(description=__doc__,
                            formatter_class=ArgumentDefaultsHelpFormatter)
    parser.add_argument("-p", "--pfile", required=False,
                        dest="pfile",
                        help="PLINK2 pfile prefix",
                        metavar="<prefix>")
    parser.add_argument("-g", "--pgen", required=False,
                        dest="pgen",
                        help="PLINK2 pgen file",
                        metavar="<filename>")
    parser.add_argument("-v", "--pvar", required=False,
                        dest="pvar",
                        help="PLINK2 pvar file",
                        metavar="<filename>")
    parser.add_argument("-s", "--psam", required=False,
                        dest="psam",
                        help="PLINK2 psam file",
                        metavar="<filename>")
    parser.add_argument("-b", "--slemm", required=True,
                        dest="slemm",
                        help="SLEMM LMM filename prefix",
                        metavar="<prefix>")
    parser.add_argument("-o", "--out", required=True,
                        dest="out",
                        help="output filename",
                        metavar="<filename>")
    parser.add_argument("-c", "--chr", required=True,
                        dest="chr",
                        help="chromosome",
                        metavar="<chr>")
    parser.add_argument("-f", "--maf",
                        dest="maf",
                        type=float,
                        default=0.0,
                        help="min minor allele frequency",
                        metavar="<freq>")
    parser.add_argument("-m", "--mac",
                        dest="mac",
                        type=int,
                        default=20,
                        help="min minor allele count",
                        metavar="<count>")
    parser.add_argument("-n", "--block",
                        dest="block",
                        type=int,
                        default=500,
                        help="number of variants to test at a time",
                        metavar="<count>")
    return parser

def center_genotypes(int8_x, mat_x):
    '''
    Fill mat_x with centered genotypes (variants in rows).
    Missing genotypes (-9) are replaced with the variant mean.
    Return allele counts and numbers of nonmissing genotypes.
    '''
    np.copyto(mat_x, int8_x)
    is_miss = None
    obs_cts = np.full([int8_x.shape[0],1], int8_x.shape[1], dtype=np.float32)
    if int8_x.min() < 0:
        is_miss = int8_x < 0
        mat_x[is_miss] = 0
        obs_cts -= is_miss.sum(axis=1, keepdims=True)
    x_sums = mat_x.sum(axis=1, keepdims=True)
    mat_x -= x_sums/np.maximum(obs_cts, 1)
    if is_miss is not None:
        mat_x[is_miss] = 0
    return x_sums, obs_cts


if __name__ == "__main__":
    start = time.time()
    
    print("*******************************************************************")
    print("* SLEMM-GWA by Jicai Jiang")
    print("* Last Modified: Sat, 26 Dec 2026")
    print("*******************************************************************")
    
    args = get_parser().parse_args()
    # check arguments
    if args.block < 1:
        print("Error: --block must be a positive integer.")
        sys.exit(1)
    pgen = None
    psam = None
    pvar = None
    if args.pfile is not None:
        pgen = args.pfile + ".pgen"
        psam = args.pfile + ".psam"
        pvar = args.pfile + ".pvar"
        if not (os.path.isfile(pgen) and os.path.isfile(psam) and os.path.isfile(pvar)):
            print("Files do not exit:", pgen, psam, pvar)
            print("Searching for bed/bim/fam files.")
            pgen = args.pfile + ".bed"
            psam = args.pfile + ".fam"
            pvar = args.pfile + ".bim"
    elif (args.pgen is not None) and (args.psam is not None) and (args.pvar is not None):
        pgen = args.pgen
        psam = args.psam
        pvar = args.pvar
    else:
        print("Genotype files are not specified. Use following arguments.")
        print("    --pfile <prefix>")
        print("    --pgen <filename> --pvar <filename> --psam <filename>")
        sys.exit()
    if not (os.path.isfile(pgen) and os.path.isfile(psam) and os.path.isfile(pvar)):
        print("Files do not exit:", pgen, psam, pvar)
        sys.exit()
    
    phenofile = args.slemm + ".reml.py.txt"
    if not os.path.isfile(phenofile):
        print("File path {} does not exist.".format(phenofile))
        sys.exit()
    gsfile = args.slemm + ".gstat.txt"
    if not os.path.isfile(gsfile):
        print("File path {} does not exist.".format(gsfile))
        sys.exit()
    vcfile = args.slemm + ".reml.vc.csv"
    if not os.path.isfile(vcfile):
        print("File path {} does not exist.".format(vcfile))
        sys.exit()
    snpfile = args.slemm + ".reml.snp.csv"
    if not os.path.isfile(snpfile):
        print("File path {} does not exist.".format(snpfile))
        sys.exit()
    
    # SLEMM gstat file
    # Compute correction factor
    cfactor = None
    window_size = None
    with open(gsfile) as fp:
        next(fp)
        # sum_xx = 0.0
        # sum_xy = 0.0
        sum_r = 0.0
        num_r = 0
        for line in fp:
            elem = line.strip().split()
            x = float(elem[7])
            y = float(elem[8])
            window_size = int(elem[10])
            # sum_xx += x*x
            # sum_xy += x*y
            sum_r += y/x
            num_r += 1
        # cfactor = sum_xy/sum_xx
        cfactor = sum_r/num_r
    print("Correction factor is", cfactor)
    # SLEMM vc file
    # Get variances
    model_snp_ct = None
    snp_var = None
    err_var = None
    with open(vcfile) as fp:
        fp.readline()
        model_snp_ct = int(fp.readline().strip().split(',')[1])
        snp_var = float(fp.readline().strip().split(',')[1])
        err_var = float(fp.readline().strip().split(',')[1])
    print("Window size (inherited from slemm --lmm --window_size) is", window_size)
    print("Block size (number of variants to test at a time) is", args.block)
    print("SNP var is", snp_var)
    print("ERR var is", err_var)
    tau = err_var/snp_var
    
    # SLEMM snp file
    ksnp_set = set()
    with open(snpfile) as fp:
        next(fp)
        for line in fp:
            elem = line.strip().split(',')
            if elem[1] == args.chr:
                ksnp_set.add(elem[0])
    ksnp_ct = len(ksnp_set)
    print("\nCount of model variants on Chr", args.chr, "is", ksnp_ct)
    if ksnp_ct == 0:
        print("Error: Is --chr", args.chr, "correctly specified?\n")
        sys.exit()
    
    '''
    Get phenotypes in SLEMM reml.py file and store 
    them in dict pheno. All the SLEMM samples are 
    in .psam file.
    '''
    pheno = {}
    covar = {}
    diagr = {}
    covar_ct = None
    with open(phenofile) as fp:
        line = fp.readline()
        covar_ct = len(line.strip().split()) - 3
        for line in fp:
            elem = line.strip().split()
            pheno.update({elem[0] : elem[1]})
            covar.update({elem[0] : elem[2:(2+covar_ct)]})
            diagr.update({elem[0] : elem[-1]})
    sample_ct = len(pheno)
    print("\nSample count in SLEMM file is", sample_ct)
    print("Number of covariates is",covar_ct)
    
    if 2*sample_ct*args.maf > args.mac:
        args.mac = int(2*sample_ct*args.maf + 0.5)
    
    '''
    Read .psam file.
    The order of samples in vec_y is the same 
    as in sample_subset.
    '''
    raw_sample_ct = 0
    sample_subset = np.empty(sample_ct, dtype=np.uint32)
    vec_y = np.empty(sample_ct, dtype=np.float32)
    mat_covar = np.empty([sample_ct,covar_ct], dtype=np.float32)
    vec_rr = np.empty(sample_ct, dtype=np.float32)
    with open(psam) as fp:
        header = None
        first_cline = None 
        for line in fp:
            if line[0] == '#':
                header = line
            else:
                first_cline = line
                break
        iid_col = 1
        if (header is not None) and (header[1] == 'I'):
            iid_col = 0
        idx = 0
        iid = first_cline.strip().split()[iid_col]
        if iid in pheno:
            sample_subset[idx] = raw_sample_ct
            vec_y[idx] = pheno[iid]
            mat_covar[idx,] = covar[iid]
            vec_rr[idx] = diagr[iid]
            idx += 1
        for line in fp:
            iid = line.strip().split()[iid_col]
            if iid is not None:
                raw_sample_ct += 1
            if iid in pheno:
                sample_subset[idx] = raw_sample_ct
                vec_y[idx] = pheno[iid]
                mat_covar[idx,] = covar[iid]
                vec_rr[idx] = diagr[iid]
                idx += 1
    raw_sample_ct += 1
    print("Raw sample count in psam is", raw_sample_ct)
    if sample_ct == raw_sample_ct:
        sample_subset = None
        print("Sample count in GWA is", sample_ct)
    else:
        print("Sample count in GWA is", sample_subset.size)
    
    is_one_rr = False
    if(np.min(vec_rr)>0.99999 and np.max(vec_rr)<1.00001):
        is_one_rr = True
    is_const_covar = False
    if(covar_ct==1 and np.max(mat_covar)==np.min(mat_covar)):
        is_const_covar = True
    
    # reciprocal square root of diagonal R
    vec_rr = 1.0/np.sqrt(vec_rr)
    mat_covar = np.transpose(np.transpose(mat_covar) * vec_rr)
    # qr decomposition of covariate matrix
    Q = linalg.qr(mat_covar, mode = "economic")[0]
    del mat_covar
    print("Completed QR decomposition of covariate matrix.")
    
    '''
    Read .pvar file.
    '''
    ksnp_list = []
    chr_start_idx = 1000000000
    chr_end_idx = 0
    raw_var_ct = 0
    with open(pvar) as fp:
        header = None
        first_cline = None 
        for line in fp:
            if line[0] == '#':
                header = line
            else:
                first_cline = line
                break
        iid_col = 1
        if (header is not None) and (header[1] == 'C'):
            iid_col = 2
        elem = first_cline.strip().split()
        iid = elem[iid_col]
        if iid in ksnp_set:
            ksnp_list.append(raw_var_ct)
        if elem[0] == args.chr:
            if chr_start_idx > raw_var_ct:
                chr_start_idx = raw_var_ct
            if chr_end_idx < raw_var_ct:
                chr_end_idx = raw_var_ct
        for line in fp:
            elem = line.strip().split()
            iid = elem[iid_col]
            if iid is not None:
                raw_var_ct += 1
            if iid in ksnp_set:
                ksnp_list.append(raw_var_ct)
            if elem[0] == args.chr:
                if chr_start_idx > raw_var_ct:
                    chr_start_idx = raw_var_ct
                if chr_end_idx < raw_var_ct:
                    chr_end_idx = raw_var_ct
    ksnp_ct = len(ksnp_list)
    print("\nIdx range for variants on chr",args.chr,"is",chr_start_idx,"-",chr_end_idx)
    tested_var_ct = chr_end_idx - chr_start_idx + 1
    print("Count of variants to be tested is", tested_var_ct)
    print("Count of model variants to be used is", ksnp_ct)
    
    if window_size > ksnp_ct:
        window_size = int(ksnp_ct/2)*2
        print("\nWarning: Window size in SLEMM was too big and reduced to", window_size)
    
    ksnp_idx = np.array(ksnp_list, np.uint32)
    window_step = int(window_size/2)
    window_ext = int(window_step/2)
    window_ct = int((ksnp_ct-window_step)/window_step)
    
    windows = []
    for i in range(window_ct):
        windows.append(ksnp_idx[i*window_step:i*window_step+window_size])
    if (ksnp_ct-window_step) % window_step != 0:
        windows.append(ksnp_idx[(ksnp_ct-window_size):ksnp_ct])
    window_ct = len(windows)
    
    window_bound = np.empty([window_ct,2], np.uint32)
    window_bound[0,0] = chr_start_idx
    window_bound[0,1] = windows[0][window_size-window_ext]
    for i in range(1,window_ct):
        window_bound[i,0] = window_bound[i-1,1]
        window_bound[i,1] = windows[i][window_size-window_ext]
    window_bound[window_ct-1,1] = chr_end_idx + 1
    print("\nCompleted building windows:")
    print(window_bound)
    
    # read pgen/bed file
    # compute intermediate terms for assoc tests, xx and xy
    print("\nStarting assoc tests...")
    st_xx = np.empty(tested_var_ct, dtype=np.float32)
    st_xy = np.empty(tested_var_ct, dtype=np.float32)
    with pgenlib.PgenReader(pgen.encode(), raw_sample_ct = raw_sample_ct, sample_subset = sample_subset) as pf:
        buf1 = np.empty([window_size,sample_ct], dtype=np.int8)
        buf2 = np.empty([window_size,sample_ct], dtype=np.float32)
        rvars = np.empty(window_size, dtype=np.float32)
        mat_h = np.empty([window_size,window_size], dtype=np.float32)
        mat_c = np.empty([window_size,window_size], dtype=np.float32)
        # genotypes of the variants tested at a time
        block_size = min(args.block, tested_var_ct)
        int8mat_x = np.empty([block_size,sample_ct], dtype=np.int8)
        fltmat_x = np.empty([block_size,sample_ct], dtype=np.float32)
        
        half_int8 = np.empty([window_step,sample_ct], dtype=np.int8)
        half = np.empty([window_step,sample_ct], dtype=np.float32)
        half_rvars = np.empty(window_step, dtype=np.float32)
        mat_corner = np.empty([window_step,window_step], dtype=np.float32)
        
        print("There are", window_ct, "windows.")
        for i in range(window_ct):
            print("  Processing window", i)
            if i == 0 or i == window_ct-1:
                pf.read_list(windows[i], buf1)
                buf2_sums, buf2_obs = center_genotypes(buf1, buf2)
                buf2_rmeans = buf2_sums/np.maximum(buf2_obs, 1)
                rvars = ((2.-buf2_rmeans) * buf2_rmeans/2.)[:,0]
                if(not is_one_rr):
                    buf2 *= vec_rr
                if(not (is_one_rr and is_const_covar)):
                    buf2 -= np.matmul(np.matmul(buf2,Q), np.transpose(Q))
                mat_h = np.matmul(buf2, np.transpose(buf2))
                
                half = buf2[window_step:,]
                half_rvars = rvars[window_step:]
            else:
                buf2[:window_step,] = half
                rvars[:window_step] = half_rvars
                pf.read_list(windows[i][window_step:], half_int8)
                half = np.empty([window_step,sample_ct], dtype=np.float32)
                half_sums, half_obs = center_genotypes(half_int8, half)
                half_rmeans = half_sums/np.maximum(half_obs, 1)
                half_rvars = ((2.-half_rmeans) * half_rmeans/2.)[:,0]
                if(not is_one_rr):
                    half *= vec_rr
                if(not (is_one_rr and is_const_covar)):
                    half -= np.matmul(np.matmul(half,Q), np.transpose(Q))
                
                buf2[window_step:,] = half
                rvars[window_step:] = half_rvars
                mat_h[:window_step,:window_step] = mat_corner
                mat_h[:window_step,window_step:] = np.matmul(buf2[:window_step,], np.transpose(half))
                mat_h[window_step:,:window_step] = np.transpose(mat_h[:window_step,window_step:])
                mat_h[window_step:,window_step:] = np.matmul(half, np.transpose(half))
            
            np.copyto(mat_corner, mat_h[window_step:,window_step:])
            mat_h.ravel()[::mat_h.shape[1]+1] += model_snp_ct*tau*rvars
            mat_c, low = linalg.cho_factor(mat_h, overwrite_a=True)
            bound_start = int(window_bound[i,0])
            bound_end = int(window_bound[i,1])
            for start_idx in range(bound_start, bound_end, block_size):
                # the last set of variants may be smaller than block_size
                end_idx = min(start_idx + block_size, bound_end)
                print("    Scanning variants", start_idx, "-", end_idx-1)
                int8_x = int8mat_x[:(end_idx-start_idx),]
                pf.read_range(start_idx, end_idx, int8_x)
                mat_x = fltmat_x[:(end_idx-start_idx),]
                x_sums, obs_cts = center_genotypes(int8_x, mat_x)
                is_rare = np.logical_or(x_sums <= args.mac, (2*obs_cts - x_sums) <= args.mac)[:,0]
                xy = np.matmul(mat_x, vec_y)
                if(not is_one_rr):
                    mat_x *= vec_rr
                if(not (is_one_rr and is_const_covar)):
                    mat_x -= np.matmul(np.matmul(mat_x,Q), np.transpose(Q))
                mat_zx = np.matmul(buf2, np.transpose(mat_x))
                xx = np.einsum('ij,ij->i', mat_x, mat_x)
                xx -= np.einsum('ij,ij->j', mat_zx, linalg.cho_solve((mat_c, low), mat_zx))
                xy[is_rare] = np.nan
                xx[is_rare] = np.nan
                st_xy[(start_idx-chr_start_idx):(end_idx-chr_start_idx)] = xy
                st_xx[(start_idx-chr_start_idx):(end_idx-chr_start_idx)] = xx
    # compute statistics for report
    st_xx /= tau
    beta = st_xy/st_xx * cfactor
    serr = np.sqrt((snp_var*cfactor)/st_xx)
    chisq = np.square(beta/serr)
    pval = chdtrc(1, chisq.astype('float64')) # same as scipy.stats.chi2.sf
    print("Computed association statistics.")
    
    # write stats to output file
    print("\nWriting stats into", args.out)
    outfp = open(args.out, "w")
    with open(pvar) as fp:
        header = None
        first_cline = None 
        for line in fp:
            if line.strip() is None:
                continue
            if line[0] == '#':
                header = line
            else:
                first_cline = line
                break
        if header is not None:
            header = header.strip() + "\tBETA\tSE\tCHISQ\tP\n"
        elif len(first_cline.split()) == 6:
            header = "CHR\tSNP\tCM\tBP\tA1\tA2\tBETA\tSE\tCHISQ\tP\n"
        else:
            header = "CHR\tSNP\tBP\tA1\tA2\tBETA\tSE\tCHISQ\tP\n"
        outfp.write(header)
        
        var_idx = 0
        if chr_start_idx == 0:
            outfp.write(first_cline.strip() +"\t"+ str(beta[0]) +"\t"+ str(serr[0]) +"\t"+ str(chisq[0]) +"\t"+ str(pval[0]) +"\n")
        for line in fp:
            if line.strip() is not None:
                var_idx += 1
                if var_idx > chr_end_idx:
                    break
                if var_idx >= chr_start_idx:
                    list_idx = var_idx - chr_start_idx
                    outfp.write(line.strip() +"\t"+ str(beta[list_idx]) +"\t"+ str(serr[list_idx]) +"\t"+ str(chisq[list_idx]) +"\t"+ str(pval[list_idx]) +"\n")
    outfp.close()
    print(int(time.time()-start), "s taken for the whole analysis.\n")

