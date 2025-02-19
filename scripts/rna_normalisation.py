import scipy.io as sio
from scipy.io import mmread
from scipy import sparse
import numpy as np

mtxFile = "matrix.RNA.matched.filt.M1only.mtx"
outFile = "matrix.RNA.matched.filt.M1only.normalised.mtx"

def do_pf(mtx, target_sum=None):
    pf = mtx.sum(1).flatten()
    mtx_pf = mtx / (pf / pf.mean())[:, None]
    if target_sum:
        mtx_pf = normalize(mtx, norm="l1") * target_sum
    return mtx_pf


def do_log_pf(mtx, pc=0.5, iter=1):
    print(f"iter: {iter}")
    log = np.log(mtx + pc)
    pf = do_pf(log)
    iter -= 1
    if iter == 0:
        return pf
    pf_up = do_pf(np.exp(pf) - 1)
    return do_log_pf(pf_up, iter)


counts = mmread(mtxFile)
counts = counts.T.tocsr()
rawmtx = counts.toarray()
mtx = do_log_pf(do_pf(rawmtx), pc=1)
mtx = mtx.T
mtx_sparse = sparse.csr_matrix(mtx)

sio.mmwrite(outFile,mtx_sparse)
