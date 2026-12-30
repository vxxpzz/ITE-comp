
# ITE-comp

<!-- ![An interior transmission eigenfunction](imgs/visit-eigenfunction-1.611124834411478.vtu0000.png) -->

<p align="center">
<img src="imgs/visit-eigenfunction-1.611124834411478.vtu0000.png" alt="An interior transmission eigenfunction" width="300">
</p>

Here you can find some Python code for computing so called Interior Transmission Eigenvalues (ITEs)
and eigenfunctions. The code uses the finite element library [NGSolve](https://ngsolve.org/) and the 
eigensolvers from the [slepc4py](https://slepc.upv.es/release/slepc4py/index.html) library. 
The output is in the form of VTK files, that can be viewed e.g. using [Visit](https://visit-dav.github.io/visit-website/index.html). 

## The ITE problem 

The interior transmission problem is an eigenvalue problem that comes up in inverse scattering theory.
The problem is simple to state, and it consists of finding $v,w \in L^2(D)$
and a wavenumber $k \in \mathbf C$, that solves the problem 

<p align="center">
<img src="imgs/ite-corner-localization.png" alt="" width="350">
</p>

where $D \subset \mathbf R^n$ is a bounded Lipschitz domain, $n \in L^\infty(D)$ is the refractive index,
and $\nu$ is the outer unit normal vector to $\partial D$.

The code here tries to implement the mixed method of finding the triple $(u,v,k)$ that is described in
Sun and Zhous book [2]. See chapter 6.5 p.217. For more on ITEs see for example the references of our paper
on singular ITE [1].


## Files

The files in the src folder contain the following:

1. ite_mixed_method.py : ITE computations.

2.  mesh_gen.py : various methods for building meshes.

3. visit_png_plots.py : script for generation of quick PNG plots with visit.


## References

[1] E.L.K. Blåsten, V. Pohjola, On the growth properties of interior transmission eigenfunctions near corners,
[https://arxiv.org/abs/2512.02819](https://arxiv.org/abs/2512.02819)

[2] J. Sun, A. Zhou, Finite element methods for eigenvalue problems. Boca Raton, FL: CRC Press (2017)
 


