module ReachabilityAnalysisExpokitExt

import ReachabilityAnalysis.Exponentiation: _exp_pade
using SparseArrays: SparseMatrixCSC
import Expokit
using Expokit: padm

_exp_pade(A::SparseMatrixCSC) = padm(A)

end  # module
