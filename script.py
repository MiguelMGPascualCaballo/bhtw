#!/usr/bin/env python
# coding: utf-8

# In[3]:


from sage.all import *

from time import perf_counter
from printing_macros import print_lemma, print_subst, print_time
from lemmas import (
    residual_norms, 
    non_degen_coeffs, 
    integral_bounds, 
    hk_norms, 
    svd_results,
    ode_resis_results,
    substituting_estimates
)

import sys


# In[4]:


def run_block(block):
    for lemma in block:
        start = perf_counter()
        verified, lemma_label, bounds = lemma()
        elapsed = perf_counter() - start
        if not verified: _failures.append(label)
        print_lemma(verified, lemma_label, bounds, elapsed)

def run_substitutions():
    verified, description = substituting_estimates()
    print_subst(verified, description)
        


# In[6]:


blocks = [
    residual_norms,
    non_degen_coeffs,
    integral_bounds,
    hk_norms,
    svd_results,
    ode_resis_results,
]

_failures = []

for x in blocks:
    run_block(x)
    
run_substitutions()

if _failures:
    print("FAILED:", _failures); sys.exit(1)


# In[ ]:




