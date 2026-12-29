
# ITE-comp

<!-- ![An interior transmission eigenfunction](imgs/visit-eigenfunction-1.611124834411478.vtu0000.png) -->

<p align="center">
<img src="imgs/visit-eigenfunction-1.611124834411478.vtu0000.png" alt="An interior transmission eigenfunction" width="300">
</p>

Here you find some Python code for computing so called Interior Transmission Eigenvalues (ITEs)
and eigenfunctions. The code uses the finite element library [NGSolve](https://ngsolve.org/) and the 
eigensolvers from the [slepc4py](https://slepc.upv.es/release/slepc4py/index.html) library. 
The output is in the form of VTK files, that can be viewed e.g. using [Visit](https://visit-dav.github.io/visit-website/index.html). 

## The ITE problem 

The interior transmission problem  consists of finding $v,w \in L^2(D)$
and a wavenumber $k \in \mathbf C$, that solves the problem 

<p align="center">
<img src="imgs/ite-corner-localization.png" alt="" width="300">
</p>

where $D \subset \mathbf R^n$ is a bounded Lipschitz domain, $n \in L^\infty(D)$ is the refractive index,
and $\nu$ is the outer unit normal vector to $\partial D$.



## Files


## References



