#!/usr/bin/env python
# coding: utf-8

################################################# NOTES ################################################
#
# This is an implementation of the mixed method for computing interior transmission
# eigenvalues and eigenfunctions. This method is documented in the book:
#
#   [1] J. Sun, A. Zhou, Finite element methods for eigenvalue problems. Boca Raton, FL: CRC Press (2017)
#
# Here implement the mixed method found in section sec. 6.5. p. 217.
#
# Libraries used: NGSolve gives FEM matrices, SLEPc computes eigenvalues and eigenfunctions.
#
######################################################################################################## 

import numpy as np
import inspect
import matplotlib.pyplot as plt
import mesh_gen

# Libraries for FEM assembly
from ngsolve import *
from ngsolve.webgui import Draw

# Libraries for eigenvalue computations
from slepc4py import SLEPc
import ngsPETSc

from pathlib import Path

PLOT_EVS = False 
NUM_EVS = 8
VERBOSE = True
OUTPUT_DIRECTORY = "."
GRID_maxh = 0.001


def saveVTK(fname, gfu, lambda_):
    """Save eigenfunctions as .vtu files"""
    v = gfu.components[0]
    w = v - lambda_ * gfu.components[1]

    # use labels v and w
    Draw(v, mesh, "v")
    Draw(w, mesh, "w")
    k_real = np.sqrt(lambda_).real

    directory = Path(OUTPUT_DIRECTORY)
    directory.mkdir(parents=True, exist_ok=True)

    vtk = VTKOutput(mesh, coefs=[v,w], names=["v", "w"], filename = OUTPUT_DIRECTORY + "/" + fname+"-"+str(k_real), subdivision = 2)
    vtk.Do()      


#mesh = mesh_gen.quad_mesh(maxh=GRID_maxh)
mesh = mesh_gen.sector_mesh( total_angle = 290,maxh=GRID_maxh)
# mesh = mesh_gen.refine_at_corner(mesh, levels=3)
# mesh = mesh_gen.square_mesh()


####################################### Assembly of FEM matrices ####################################### 
# To understand the weak formulation see pages 218-219 in [1]. 
# The original ITE pair is (w,v) and we set u = w-v, see p. 187 in [1].
#
#   Δ w + λ n(x) w = 0       in  Ω,         
#   Δ v + λ v = 0            in  Ω,         
#   w - v = 0                on  ∂Ω, 
#   ∂_ν w - ∂_ν v = 0        on  ∂Ω. 
#
# Mixed weak form used in the code.
# Write (p, q) for the trial functions called (v, u) in X.TnT().
# Find λ and a nonzero (p, q) ∈  S_h × S_{h,0} such that
#
#   (∇ p, ∇σ) = λ (p, σ) ∀ σ ∈  S_{h,0},
#   (∇ q, ∇τ) + ((n-1)p, τ) = λ (nq, τ) ∀ τ ∈ S_h.
#
# Where: v = p, w = p - λ q.

n_coeff = CoefficientFunction(16.0)
order=2
Sh  = H1(mesh, order=order)                   # H^1(Omega)
Sh0 = H1(mesh, order=order, dirichlet=".*")   # H^1_0(Omega)
X = Sh * Sh0


# This specifies the trial and test functions (TnT). [NOTE: the variable names (p,q) would make more sense.] 
(v, u), (tau, sigma) = X.TnT()
# tau   tests the Sh  component -> plays the role of "psi" in eq. 2 (test space H^1)
# sigma tests the Sh0 component -> plays the role of "phi" in eq. 1 (test space H^1_0)

a = BilinearForm(X)
a += (grad(v)*grad(sigma) + grad(u)*grad(tau) + (n_coeff - 1)*v*tau) * dx
a.Assemble()

b = BilinearForm(X)
b += (v*sigma + n_coeff*u*tau) * dx
b.Assemble()

####################################### Eigenvalue Computations ####################################### 

# print(inspect.signature(ngsPETSc.createFromBilinearForm))

opts = {
    "eps_type": "krylov-schur",
    "eps_smallest_magnitude": None,
    "eps_tol": 1e-6
}

free = X.FreeDofs()
A_ngs, A_petsc = ngsPETSc.createFromBilinearForm( a, freeDofs=free, solverParameters=opts)
B_ngs, B_petsc = ngsPETSc.createFromBilinearForm( b,X.FreeDofs(),opts)

# Convert from sparse to dense matrices. This seems to be needed for KRYLOVSCHUR+SINVERT to avoi pivoting. 
A_dense = A_petsc.convert("dense")
B_dense = B_petsc.convert("dense")

# This creates an eigenvalue solver:
eps = SLEPc.EPS().create()

# The problem we are looking at is of the form generalized form:  Ax = λ Bx:
eps.setOperators(A_petsc, B_petsc)

# Specify that this  is a generalized non-Hermitian eigenproblem:
eps.setProblemType(SLEPc.EPS.ProblemType.GNHEP)

# Pick the Krylov solver:
eps.setType(SLEPc.EPS.Type.KRYLOVSCHUR)
# eps.setType(SLEPc.EPS.Type.ARNOLDI)
# eps.setType(SLEPc.EPS.Type.GD)
# eps.setType(SLEPc.EPS.Type.JD)

# st = spectral transformation. SINVERT = shift-and-invert.
# This means that we look instead at the eigenvalue problem: A^{-1}B x = λ^{-1} x,
# so that small eigenvalues become large and vice versa.
st = eps.getST()
st.setType(SLEPc.ST.Type.SINVERT)
st.setShift(0.0)

print("ST type:", st.getType())
print("Shift:", st.getShift())

# Set number of eigenpairs that we want:
eps.setDimensions(nev=NUM_EVS)

# reads the PETSc/SLEPc options database. This can override earlier settings...
eps.setFromOptions()

# Solve the eigenvalue  problem:
eps.solve()

# Display debug data:
if VERBOSE:
    print("Converged:", eps.getConverged())
    print("Iterations:", eps.getIterationNumber())
    print("Reason:", eps.getConvergedReason())
    print("Type:", eps.getType())
    print("Problem type:", eps.getProblemType())

nconv = eps.getConverged()
eigenvalues = []
# Allocate two PETSc vectors compatible with the matrix A_petsc 
vr, vi = A_petsc.getVecs()
for i in range(nconv):
    # Put eigenvector i in vr, vi 
    eig = eps.getEigenpair(i, vr, vi)
    print(f"Eigenvalue {i}: {np.sqrt(eig)}")  #  -- Original : {eig}")
    eigenvalues.append(np.sqrt(eig))

eigenvalues = np.array(eigenvalues)

if PLOT_EVS == True:
    plt.figure(figsize=(6, 6))
    plt.scatter(eigenvalues.real, eigenvalues.imag, color='blue', zorder=5)
    plt.axhline(0, color='black', linewidth=0.8)
    plt.axvline(0, color='black', linewidth=0.8)
    plt.grid(True, linestyle='--', alpha=0.6)

    # Formatting
    plt.xlabel('(Re)')
    plt.ylabel('(Im)')
    plt.title('Eigenvalues')
    plt.axis('equal')  
    plt.show()


# Save eigenfunction VTK files
for i in range(nconv):
    # Allocates two vector buffers with layouts compatible with the matrix A_petsc
    vr, vi = A_petsc.getVecs()

    # NumPy view of the coefficients in vr.
    x = vr.getArray()
    lambda_ = eps.getEigenpair(i, vr, vi)

    # FreeDofs(): gets a Boolean mask with one entry per coefficient slot in X. 
    #   True  =  the solver was free to determine that coefficient. 
    #   False =  prescribed zero boundary coefficient of the second field.
    fd = X.FreeDofs()

    # Make the mask give indices in an array
    free = [i for i in range(X.ndof) if fd[i]]

    # Create the finite-element function that holds (u,v) 
    gfu = GridFunction(X)

    # Numpy view version of gfu
    coeffs = gfu.vec.FV().NumPy()

    # Sets every slot in gfu first to zero, to get boundary right. 
    coeffs[:] = 0

    # Set the other slots to the values in x.
    coeffs[free] = x
    saveVTK( "eigenfunction", gfu, lambda_)








