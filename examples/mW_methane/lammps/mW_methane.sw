# mW water and united-atom methane (M)
# water:   Molinero and Moore, J. Phys. Chem. B 113, 4008 (2009)
# methane: Jacobson and Molinero, J. Phys. Chem. B 114, 7302 (2010)
# Stillinger-Weber form; epsilon in kcal/mol, sigma in Angstrom (units real).
# Only the triplet of three waters has a three-body term (lambda = 23.15); every
# triplet with a methane has lambda = 0. The two-body term of a pair i-j is taken
# from the entry "i j j".
# elem1 elem2 elem3 epsilon sigma a lambda gamma costheta0 A B p q tol
mW mW mW 6.189 2.3925 1.80 23.15 1.20 -0.333333333333 7.049556277 0.6022245584 4.0 0.0 0.0
M  M  M  0.340 4.08   1.80 0.0   1.20 -0.333333333333 7.049556277 0.6022245584 4.0 0.0 0.0
mW M  M  0.180 4.00   1.80 0.0   1.20 -0.333333333333 7.049556277 0.6022245584 4.0 0.0 0.0
M  mW mW 0.180 4.00   1.80 0.0   1.20 -0.333333333333 7.049556277 0.6022245584 4.0 0.0 0.0
mW mW M  6.189 2.3925 1.80 0.0   1.20 -0.333333333333 7.049556277 0.6022245584 4.0 0.0 0.0
mW M  mW 6.189 2.3925 1.80 0.0   1.20 -0.333333333333 7.049556277 0.6022245584 4.0 0.0 0.0
M  mW M  0.180 4.00   1.80 0.0   1.20 -0.333333333333 7.049556277 0.6022245584 4.0 0.0 0.0
M  M  mW 0.180 4.00   1.80 0.0   1.20 -0.333333333333 7.049556277 0.6022245584 4.0 0.0 0.0
