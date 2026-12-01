"""
parallel leakages math
to compute gradient

With polarized source 

p,q are baselines
m,n are polarization hands
"""

from collections import defaultdict

import sys
import pandas as pd
from sympy import (symbols, Matrix, I, re, im, expand, conjugate, Derivative, latex, cos, sin, exp, cse, numbered_symbols)
from sympy.printing.pycode import PythonCodePrinter
# from sympy.printing.ccode import CCodePrinter

class CustomPythonPrinter(PythonCodePrinter):
    def _print_ImaginaryUnit(self, expr):
        return "I"

    def _print_Pow(self, expr):
        base, exp = expr.as_base_exp()
        # Intercept when the exponent is exactly 2
        if exp == 2:
            base_str = self._print(base)
            return f"({base_str} * {base_str})"
        elif exp == 3:
            base_str = self._print(base)
            return f"({base_str} * {base_str} * {base_str})"

        # Fall back to default behavior for all other powers
        return super()._print_Pow(expr)

    def _print_conjugate(self, expr):
        ist = self._print(expr.args[0])
        return f"c{ist}"


gp_r, gp_l = symbols('g_p^{r} g_p^{l}')
gq_r, gq_l = symbols('g_q^{r} g_q^{l}')

lp_rl, lp_lr = symbols('l_p^{rl} l_p^{lr}')
lq_rl, lq_lr = symbols('l_q^{rl} l_q^{lr}')

phi_p, phi_q = symbols('phi_p phi_q', real=True)
# xp, xq     = symbols('xp xq')
xp     = exp ( I * phi_p )
xq     = exp ( I * phi_q )
## replace xp*conjugate(xp) : 1
## replace xq*conjugate(xq) : 1

#########################
gp_rr  = gp_r * xp
gp_rl  = gp_r * lp_rl
gp_lr  = gp_l * lp_lr * xp
gp_ll  = gp_l
 
gq_rr  = gq_r * xq
gq_rl  = gq_r * lq_rl
gq_lr  = gq_l * lq_lr * xq
gq_ll  = gq_l

#########################

m_rr, m_rl, m_lr, m_ll     = symbols('m^{rr} m^{rl} m^{lr} m^{ll}')
d_rr, d_rl, d_lr, d_ll     = symbols('d_{pq}^{rr} d_{pq}^{rl} d_{pq}^{lr} d_{pq}^{ll}')

gp   = Matrix([[gp_rr, gp_rl], [gp_lr, gp_ll]])
gq   = Matrix([[gq_rr, gq_rl], [gq_lr, gq_ll]])
gqh  = gq.transpose().conjugate()

mm   = Matrix([[m_rr, m_rl], [m_lr, m_ll]])

fff  = gp * mm * gqh

frr  = expand ( fff[0,0] )
frl  = expand ( fff[0,1] )
flr  = expand ( fff[1,0] )
fll  = expand ( fff[1,1] )

## residuals
err  = d_rr - frr
erl  = d_rl - frl
elr  = d_lr - flr
ell  = d_ll - fll

## norm
srr  = expand ( conjugate(err) * err )
srl  = expand ( conjugate(erl) * erl )
slr  = expand ( conjugate(elr) * elr )
sll  = expand ( conjugate(ell) * ell )

### sum of all 
sss   = srr + srl + slr + sll
### do not keep which is trivially 1
sss   = sss.subs({xp*conjugate(xp):1, xq*conjugate(xq):1})
# arger = lambda t,a,b,c,d : sss.diff(t).collect( (Derivative(conjugate(t),t), conjugate(a), conjugate(b), conjugate(c), conjugate(d)), evaluate=False)

## i want to print cxxcode
## using python because the expressing is simple
## using std::conj;
print_settings  = CustomPythonPrinter (settings={'user_functions':{'conjugate':'conj','sin':'sin', 'cos':'cos', 'exp':'exp'}})
# print_settings  = CCodePrinter (settings={'user_functions':{'conjugate':'conj'}})
printer     = lambda p : print_settings.doprint(p).replace("_","").replace("^","")
## replace sub/super scripts because my variable names do not have them
def arger (t, terms, popdkey=True): 
    """
    Derivative(conjugate(z),z) term is ignored
    Wirtinger derivative

    m_rr, m
    """
    cerms = [conjugate(t) for t in terms]

    ###
    dkey  = Derivative(conjugate(t),t)
    kv = sss.diff(t).collect( 
        (
            dkey,
            *cerms
        ), 
    evaluate=False)
    if popdkey:
        kv.pop ( dkey )
    ###
    tv    = {conjugate(k):conjugate(v) for k,v in kv.items()}
    lv    = "+".join([latex(k*v) for k,v in tv.items()])
    dv    = {printer(k):printer(v) for k,v in tv.items()}
    ev    = 0
    for k,v in kv.items():
        ev += k*v
    return lv,dv,tv, expand(ev)

## collect terms
terms = [d_rr, d_rl, d_lr, d_ll, gp_r, gp_l]
p_rr  = arger ( gp_r, terms )
p_ll  = arger ( gp_l, terms )
p_xp  = arger ( phi_p, terms, popdkey=False )
p_    = [p_rr[3], p_ll[3], p_xp[3]]

terms = [conjugate(d_rr), conjugate(d_rl), conjugate(d_lr), conjugate(d_ll), gq_r, gq_l]
q_rr  = arger ( gq_r, terms )
q_ll  = arger ( gq_l, terms )
q_xp  = arger ( phi_q, terms, popdkey=False )
q_    = [q_rr[3], q_ll[3], q_xp[3]]

### latex printing
## switching it off when generating code
# print ("GPRR", p_rr[0], sep='\n')
# print ("GPRL", p_rl[0], sep='\n')
# print ("GPLR", p_lr[0], sep='\n')
# print ("GPLL", p_ll[0], sep='\n')
# print ("GQRR", q_rr[0], sep='\n')
# print ("GQRL", q_rl[0], sep='\n')
# print ("GQLR", q_lr[0], sep='\n')
# print ("GQLL", q_ll[0], sep='\n')

### model forward pass
print ("-----MODELFORWARDPASS----")

print ( "RR",  printer ( frr ), sep='\n' )
print ( "RL",  printer ( frl ), sep='\n' )
print ( "LR",  printer ( flr ), sep='\n' )
print ( "LL",  printer ( fll ), sep='\n' )

print ("-----MODELFORWARDPASS----")

def codeprintaction ( vv, enames, sym ):
    """

    tag:

    exps: cse expression definitions
    vals: the array

    """

    defs, exps = cse ( vv, ignore=(d_rr, d_rl, d_lr, d_ll), symbols=numbered_symbols(sym) )
    print ("##### DEFS #####")

    for (_dk, _dv) in defs:
        stmt = f"const complex_type {printer(_dk)} ( {printer(_dv)} ) ;"
        print ( stmt )

    print ("##### EXPS #####")

    for _en, _ex in zip ( enames, exps ):
        print ( _en, printer(_ex), "", sep='\n' )

## this is separate
# print ("\n---------- GPRR, GPLL, XP ------------\n")
# codeprintaction ( p_, ['gp_r', 'gp_l', 'phi_p'], "p"  )
# print ("\n---------- GQRR, GQLL, XQ ------------\n")
# codeprintaction ( p_, ['gq_r', 'gq_l', 'phi_q'], "q"  )

print ("\n---------- G[P,Q]RR, G[P,Q]LL, X[P,Q] ------------\n")
pq_ = [p_rr[3], q_rr[3],  p_ll[3], q_ll[3], p_xp[3], q_xp[3] ]
codeprintaction (pq_ , ['gp_r', 'gq_r', 'gp_l', 'gq_l', 'phi_p', 'phi_q'], "x"  )
