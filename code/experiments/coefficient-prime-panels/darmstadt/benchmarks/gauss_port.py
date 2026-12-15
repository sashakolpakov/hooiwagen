"""Prepare the original author's GaussSieve sources for a bounded native trial."""
# Original software notice for the upstream source fragments below.
# Copyright 2010 The Regents of the University of California
# All Rights Reserved
#
# Permission to use, copy, modify and distribute any part of this software for
# educational, research and non-profit purposes, without fee, and without a
# written agreement is hereby granted, provided that the above copyright
# notice, this paragraph and the following three paragraphs appear in all
# copies.
#
# Those desiring to incorporate this software into commercial products or use
# for commercial purposes should contact the Technology Transfer &
# Intellectual Property Services, University of California, San Diego, 9500
# Gilman Drive, Mail Code 0910, La Jolla, CA 92093-0910, Ph: (858) 534-5815,
# FAX: (858) 534-7345, E-MAIL:invent@ucsd.edu.
#
# IN NO EVENT SHALL THE UNIVERSITY OF CALIFORNIA BE LIABLE TO ANY PARTY FOR
# DIRECT, INDIRECT, SPECIAL, INCIDENTAL, OR CONSEQUENTIAL DAMAGES, INCLUDING
# LOST PROFITS, ARISING OUT OF THE USE OF THIS SOFTWARE, EVEN IF THE
# UNIVERSITY OF CALIFORNIA HAS BEEN ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# THE SOFTWARE PROVIDED HEREIN IS ON AN "AS IS" BASIS, AND THE UNIVERSITY OF
# CALIFORNIA HAS NO OBLIGATION TO PROVIDE MAINTENANCE, SUPPORT, UPDATES,
# ENHANCEMENTS, OR MODIFICATIONS.  THE UNIVERSITY OF CALIFORNIA MAKES NO
# REPRESENTATIONS AND EXTENDS NO WARRANTIES OF ANY KIND, EITHER IMPLIED OR
# EXPRESS, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF
# MERCHANTABILITY OR FITNESS FOR A PARTICULAR PURPOSE, OR THAT THE USE OF THE
# SOFTWARE WILL NOT INFRINGE ANY PATENT, TRADEMARK OR OTHER RIGHTS.
#
# Author: Panagiotis Voulgaris

import argparse
import re
from pathlib import Path

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("src",type=Path,help="Freshly extracted official GSieve_beta_0_1 source directory")
d=p.parse_args().src

def update(file,old,new):
    path=d/file
    s=path.read_text()
    assert s.count(old)==1,(file,old)
    path.write_text(s.replace(old,new))

p=d/'common.h'
s=p.read_text()
start=s.index("NTL_vector_decl")
end=s.index("// It is efficient",start)
p.write_text(s[:start]+"using vec_int64 = NTL::Vec<int64>;\nusing mat_int64 = NTL::Mat<int64>;\nusing mat_double = NTL::Mat<double>;\n\n"+s[end:])
p=d/'common.cc'
s=p.read_text();start=s.index("NTL_vector_impl");end=s.index("ListPoint* NewListPoint",start)
p.write_text(s[:start]+s[end:])
# Modern NTL's NTL_CLIENT no longer makes namespace std visible.
update("common.h","NTL_CLIENT","NTL_CLIENT\nusing namespace std;")
# Preserve full-grade output on the official rank-256 inputs.
update("gsieve.h","int UpdateList","int64 UpdateList")
update("gsieve.cc","int GSieve::UpdateList","int64 GSieve::UpdateList")
# Restore exact integer arithmetic after the sampler has chosen integral coefficients.
update("sampler.cc","lp->v[i] += coef_[j] * B_[j][i];",
       "lp->v[i] += static_cast<int64>(coef_[j]) * B_[j][i];")
# No double quotient rounding in the sieve reduction. Numerator uses spare wide bits.
update("common.cc","long q = round((double) dot / p2->norm);",
       "const __int128 a = dot; const __int128 den = p2->norm;\n"
       "  long q = (a < 0 ? -1 : 1) * (long)((2*(a<0?-a:a)+den)/(2*den));")
update("gsieve.cc","#include \"gsieve.h\"","#include \"gsieve.h\"\n#include <chrono>\n#include <cstdlib>")
update("gsieve.cc","  // Loop till you find",'''  auto start=std::chrono::steady_clock::now();
  const double seconds=std::stod(std::getenv("GS_BUDGET"));
  auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
  double next_report=60;
  cout << "candidate init " << list_.front()->norm << " " << list_.front()->v << endl;
  // Loop till you find''')
update("gsieve.cc","    iterations_++;",'''    if (elapsed()>=seconds) break;
    if (elapsed()>=next_report) {
      cout << "progress " << elapsed() << " " << iterations_ << " " << collisions_ << " " << list_.size()
           << " " << best_sqr_norm_ << endl;
      next_report+=60;
    }
    iterations_++;''')
update("gsieve.cc","      best_sqr_norm_ = current_norm;\n    }",
       "      best_sqr_norm_ = current_norm;\n      cout << \"candidate new \" << current_norm << \" \" << current_point->v << endl;\n    }")
update("gsieve.cc","  if (verbose_) {",'''  cout << "sieve_seconds " << elapsed() << endl;
  cout << "stop " << (best_sqr_norm_<=goal_sqr_norm_?"goal":(collisions_>=0.1*max_list_size_+200?"collisions":"wall")) << endl;
  if (verbose_) {''')
update("gsieve_main.cc","  G_BKZ_FP(B, 0.99, 20);",
       "  srand(2560512); /* the experiment supplies and verifies its own basis. */")
