"""
e8defects -- the E8 T-system from (1,2)-perturbed defects of the Ising model.

Companion code to the sections "The E8 T-system from perturbed defects" (label sec:E8_1) and "Subleading
asymptotic defects" (sec:E8_2) of
F. Ambrosino, A. Konechny, I. Runkel, G. M. T. Watts,
"Infrared fixed points of defect flows from fusion relations".

Modules
    arith      exact and modular arithmetic over Q(w), w = exp(i pi/16)
    quiver     Ising F, R symbols, quiver representations, shifts, fusion
    morphisms  Hom spaces mod p, certified short exact sequences and isomorphisms
    pretty     LaTeX rendering of elements and matrices over Q(w)
    e8         E8 Dynkin data, UV contents, masses
    report     structured output of a check
    claims     the statements of the paper and the code that checks each of them
    explore    decomposition of fused defects: fusion relations generated on demand
    towers     exact exponents of the asymptotic towers in the 32 sectors
    runner     entry points for the command line and the web page
"""
__version__ = "0.1.0"
