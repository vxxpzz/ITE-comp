# ITE-comp

Here you find some Python code for computing so called Interior Transmission Eigenvalues (ITEs)
and eigenfunctions. The code uses the finite element library [NGSolve](https://ngsolve.org/) and the 
eigensolvers from the [slepc4py](https://slepc.upv.es/release/slepc4py/index.html) library. 
The output is in the form of VTK files, that can be viewed e.g. using [Visit](https://visit-dav.github.io/visit-website/index.html). 

## The ITE problem 

The interior transmission problem  consists of finding $v,w \in L^2(D)$
and a wavenumber $k \in \mathbf C$, that solves the problem 
$$
(\Delta + k^2) v = 0, \quad &\text{ in  }\quad D, \\
(\Delta + k^2n) w = 0, \quad &\text{ in }\quad D, \\
\partial^j_\nu v = \partial^j_\nu w, \quad &\text{  on }\quad\partial D, \quad j=0,1, 
$$
where $D \subset \mathbf R^n$ is a bounded Lipschitz domain, $n \in L^\infty(D)$ is the refractive index,
and $\nu$ is the outer unit normal vector to $\partial D$.



## Files


## References



