# The Fixed Membrane Eigenvalue Problem

+ M. Kac, **Can One Hear the Shape of a Drum?**, [The American Mathematical Monthly vol. 73, pp. 1-23 (1966)](https://doi.org/10.2307/2313748)

+ J. Descloux, M. Tolley, **An accurate algorithm for computing the eigenvalues of a polygonal membrane**, [Computer Methods in Applied Mechanics and Engineering vol. 39, pp. 37-53 (1983)](https://doi.org/10.1016/0045-7825(83)90072-5)
  
+ C. Gordon, D. Webb, S. Wolpert, **Isospectral plane domains and surfaces via Riemannian orbifold**, [Invent Math vol. 110, pp. 1–22 (1992)](https://doi.org/10.1007/BF01231320)
  
+ T. A. Driscoll, **Eigenmodes of Isospectral Drums**, [SIAM REV. vol. 39, pp. 1-17, (1997)](https://doi.org/10.1137/S0036144595285069)

+ D.S. Grebenkov, B.-T. Nguyen, **Geometrical structure of laplacian eigenfunctions**, [SIAM Review vol. 55, pp. 601-667 (2013)](https://doi.org/10.1137/120880173)

+ B.-T. Nguyen, D.S. Grebenkov, **Localization of Laplacian Eigenfunctions in Circular, Spherical, and Elliptical Domains**, [SIAM Journal on Applied Mathematics vol. 73, pp. 780-803 (2013)](https://doi.org/10.1137/120869857)
  
+ [libmesh/examples/eigenproblems/eigenproblems_ex3/eigenproblems_ex3.C](https://github.com/libMesh/libmesh/tree/master/examples/eigenproblems/eigenproblems_ex3)

## 1. Physical setting

Consider an elastic membrane (an idealised drum head) that occupies a bounded planar region $\Omega \subset \mathbb{R}^2$ at rest. The boundary $\partial\Omega$ is clamped, so the membrane cannot move there. Let $u(x,y,t)$ denote the small transverse displacement of the membrane. For small amplitudes, $u$ obeys the two-dimensional wave equation

$$
\frac{\partial^2 u}{\partial t^2} = c^2 \Delta u \quad \text{in } \Omega \times (0,\infty),
$$

where $c > 0$ is the wave speed (determined by tension and surface density) and

$$
\Delta = \frac{\partial^2}{\partial x^2} + \frac{\partial^2}{\partial y^2}
$$

is the Laplacian. The fixed-membrane condition is the homogeneous Dirichlet boundary condition

$$
u(x,y,t) = 0 \quad \text{on } \partial\Omega, \quad t > 0,
$$

together with initial conditions $u(x,y,0)$ and $u_t(x,y,0)$.

## 2. Separation of variables

Seek solutions of the form $u(x,y,t) = \varphi(x,y)\,T(t)$. Substituting into the wave equation gives

$$
\varphi\, T'' = c^2 (\Delta \varphi)\, T
\quad\Longrightarrow\quad
\frac{T''(t)}{c^2 T(t)} = \frac{\Delta \varphi(x,y)}{\varphi(x,y)}.
$$

The left side depends only on $t$ and the right side only on $(x,y)$, so both equal a constant, which we call $-\lambda$. This yields two ordinary or partial problems:

$$
T'' + \lambda c^2 T = 0,
$$

$$
\boxed{\; -\Delta \varphi = \lambda \varphi \ \text{ in } \Omega, \qquad \varphi = 0 \ \text{ on } \partial\Omega. \;}
$$

The second line is the **fixed membrane eigenvalue problem**, also called the Dirichlet eigenvalue problem for the Laplacian. Its nontrivial solutions $\varphi_k$ are the **modes** (or eigenfunctions) and the constants $\lambda_k$ are the **eigenvalues**.

The time equation has solutions $T(t) = A\cos(\omega_k t) + B\sin(\omega_k t)$ with

$$
\omega_k = c\sqrt{\lambda_k}.
$$

Hence the membrane's natural frequencies are $\omega_k/(2\pi)$. Each eigenvalue corresponds to a standing-wave pattern, and the general motion is a superposition of these modes:

$$
u(x,y,t) = \sum_{k=1}^{\infty} \left( A_k \cos(\omega_k t) + B_k \sin(\omega_k t) \right) \varphi_k(x,y).
$$

The coefficients $A_k, B_k$ are determined by the initial data through Fourier expansion in the eigenfunctions.

## 3. Functional-analytic framework

### 3.1 The operator

Define the Dirichlet Laplacian $A = -\Delta$ on $L^2(\Omega)$ with domain

$$
D(A) = H^2(\Omega) \cap H^1_0(\Omega).
$$

The eigenvalue problem is then $A\varphi = \lambda\varphi$. The space $H^1_0(\Omega)$ is the closure of $C_c^\infty(\Omega)$ in the $H^1$ norm; it encodes the zero boundary values in a weak sense.

### 3.2 Weak formulation

Multiply $-\Delta\varphi = \lambda\varphi$ by a test function $v \in H^1_0(\Omega)$ and integrate by parts. Since $v$ vanishes on the boundary, the boundary term disappears, and we obtain: find $\varphi \in H^1_0(\Omega)$, $\lambda \in \mathbb{R}$, such that

$$
\int_\Omega \nabla\varphi \cdot \nabla v \, dA = \lambda \int_\Omega \varphi\, v \, dA \quad \text{for all } v \in H^1_0(\Omega).
$$

This weak form is the basis for finite element discretisation.

### 3.3 Key properties

The Dirichlet Laplacian has the following structure for a bounded domain $\Omega$ with reasonable boundary (for instance Lipschitz):

1. **Self-adjointness.** $A$ is symmetric and nonnegative on its domain, so its eigenvalues are real.

2. **Positivity.** Taking $v = \varphi$ in the weak form gives

$$
\lambda = \frac{\displaystyle\int_\Omega |\nabla\varphi|^2\, dA}{\displaystyle\int_\Omega \varphi^2\, dA} > 0 \quad \text{for every eigenvalue},
$$

with the numerator strictly positive because $\varphi \neq 0$ and $\varphi$ vanishes on the boundary (Poincaré inequality).

3. **Discrete spectrum.** The embedding $H^1_0(\Omega) \hookrightarrow L^2(\Omega)$ is compact (Rellich–Kondrachov), so $A^{-1}$ is compact. Consequently the spectrum consists of a sequence of eigenvalues

$$
0 < \lambda_1 < \lambda_2 \le \lambda_3 \le \cdots \to \infty,
$$

each of finite multiplicity.

4. **Orthonormal complete basis.** The eigenfunctions can be chosen so that $\{\varphi_k\}$ is an orthonormal basis of $L^2(\Omega)$:

$$
\int_\Omega \varphi_j \varphi_k \, dA = \delta_{jk}.
$$

Any $f \in L^2(\Omega)$ therefore has the expansion $f = \sum_k \langle f, \varphi_k\rangle \varphi_k$, convergent in $L^2$.

5. **Simplicity of the first eigenvalue.** $\lambda_1$ is simple, and its eigenfunction $\varphi_1$ can be chosen strictly positive in $\Omega$ when $\Omega$ is connected. This follows from the fact that $|\varphi_1|$ is also a minimiser of the Rayleigh quotient, together with the strong maximum principle.

6. **Nodal structure.** Higher eigenfunctions change sign. Courant's nodal domain theorem states that $\varphi_k$ has at most $k$ nodal domains (connected components of $\{\varphi_k \neq 0\}$), and in fact at least two for $k \ge 2$ in a connected domain.

## 4. Variational characterisation

The eigenvalues are the critical values of the Rayleigh quotient

$$
R[u] = \frac{\displaystyle\int_\Omega |\nabla u|^2\, dA}{\displaystyle\int_\Omega u^2\, dA}, \qquad u \in H^1_0(\Omega)\setminus\{0\}.
$$

The Courant–Fischer min-max principle gives

$$
\lambda_k = \min_{\substack{V \subset H^1_0(\Omega)\\ \dim V = k}} \ \max_{\substack{u \in V\\ u \neq 0}} R[u].
$$

In particular,

$$
\lambda_1 = \min_{u \in H^1_0(\Omega)\setminus\{0\}} R[u],
$$

the so-called **Rayleigh principle**. This is the most useful tool for estimating $\lambda_1$: any trial function that vanishes on $\partial\Omega$ gives an upper bound.

## 5. Explicit solutions

### 5.1 Rectangle

Let $\Omega = (0,a)\times(0,b)$. Separation of variables in Cartesian coordinates gives

$$
\varphi_{mn}(x,y) = \sin\!\left(\frac{m\pi x}{a}\right)\sin\!\left(\frac{n\pi y}{b}\right), \qquad m,n = 1,2,3,\dots
$$

$$
\lambda_{mn} = \pi^2\left(\frac{m^2}{a^2} + \frac{n^2}{b^2}\right).
$$

If $a/b$ is irrational, the eigenvalues are distinct for distinct pairs $(m,n)$, so every eigenvalue is simple. If $a/b$ is rational, degeneracies occur.

Example: for a unit square, $\lambda_{11} = 2\pi^2$, and $\lambda_{12} = \lambda_{21} = 5\pi^2$ with two-fold degeneracy.

### 5.2 Disk

Let $\Omega = \{r < a\}$. In polar coordinates the Laplacian is $\Delta = \partial_r^2 + r^{-1}\partial_r + r^{-2}\partial_\theta^2$. Separation gives $\varphi = R(r)\Theta(\theta)$ with $\Theta = \cos(n\theta)$ or $\sin(n\theta)$, $n \ge 0$, and $R(r) = J_n(\sqrt{\lambda}\, r)$, where $J_n$ is the Bessel function of the first kind. The boundary condition $R(a) = 0$ forces

$$
\sqrt{\lambda_{n,k}}\, a = j_{n,k},
$$

where $j_{n,k}$ is the $k$-th positive zero of $J_n$. Therefore

$$
\lambda_{n,k} = \left(\frac{j_{n,k}}{a}\right)^2, \qquad n = 0,1,2,\dots,\quad k = 1,2,\dots
$$

The fundamental mode is radially symmetric with $\lambda_{0,1} = (j_{0,1}/a)^2$, where $j_{0,1} \approx 2.4048$. The modes with $n \ge 1$ are doubly degenerate because both $\cos(n\theta)$ and $\sin(n\theta)$ give the same eigenvalue.

### 5.3 Other shapes

Equilateral triangles, circular sectors, and some ellipses admit closed forms via special functions or the method of images. For a general domain no closed form is known, and numerical methods are required.

## 6. Qualitative and quantitative results

### 6.1 Domain monotonicity

If $\Omega_1 \subset \Omega_2$, then for each $k$,

$$
\lambda_k(\Omega_1) \ge \lambda_k(\Omega_2).
$$

Intuitively, a smaller membrane is stiffer and vibrates faster. This follows directly from the min-max characterisation, since $H^1_0(\Omega_1) \subset H^1_0(\Omega_2)$ after extension by zero.

### 6.2 Faber–Krahn inequality

Among all domains of a given area, the disk has the smallest first eigenvalue:

$$
\lambda_1(\Omega) \ge \lambda_1(\Omega^*) = \frac{\pi\, j_{0,1}^2}{|\Omega|},
$$

where $\Omega^*$ is the disk with the same area as $\Omega$. This is the membrane analogue of the isoperimetric principle and was proved independently by Faber and Krahn.

### 6.3 Weyl's law

Let $N(\lambda)$ count eigenvalues below $\lambda$, counted with multiplicity. Weyl's asymptotic formula in two dimensions is

$$
N(\lambda) \sim \frac{|\Omega|}{4\pi}\, \lambda \qquad (\lambda \to \infty),
$$

where $|\Omega|$ is the area. Equivalently, $\lambda_k \sim 4\pi k / |\Omega|$. The leading term depends only on area; boundary length enters only in the next-order correction:

$$
N(\lambda) = \frac{|\Omega|}{4\pi}\lambda - \frac{|\partial\Omega|}{4\sqrt{\pi}}\sqrt{\lambda} + o(\sqrt{\lambda}).
$$

This is the basis of Kac's question "Can one hear the shape of a drum?" The answer is no: Gordon, Webb and Wolpert (1992) constructed two non-congruent planar domains with identical Dirichlet spectra.

## 7. Numerical approaches

### 7.1 Finite element method (Rayleigh–Ritz)

Choose a finite-dimensional subspace $V_h \subset H^1_0(\Omega)$ with basis $\{\psi_i\}$, for instance piecewise linear functions on a triangulation. Writing $\varphi_h = \sum_j c_j \psi_j$ and testing the weak form against each $\psi_i$ yields the generalised matrix eigenproblem

$$
K\mathbf{c} = \lambda_h M \mathbf{c},
$$

where

$$
K_{ij} = \int_\Omega \nabla\psi_i \cdot \nabla\psi_j\, dA \quad \text{(stiffness)}, \qquad M_{ij} = \int_\Omega \psi_i\psi_j\, dA \quad \text{(mass)}.
$$

Both matrices are symmetric and positive definite. The Rayleigh–Ritz bounds guarantee $\lambda_{h,k} \ge \lambda_k$ for every $k$, and the error typically scales as $O(h^2)$ for eigenvalues with standard linear elements.

### 7.2 Finite differences

On a rectangular or regular grid with spacing $h$, the five-point stencil gives

$$
-\frac{u_{i+1,j} - 2u_{i,j} + u_{i-1,j}}{h^2} - \frac{u_{i,j+1} - 2u_{i,j} + u_{i,j-1}}{h^2} = \lambda\, u_{i,j},
$$

with $u = 0$ at boundary nodes. This is a sparse symmetric eigenproblem; Lanczos-type solvers handle it efficiently.

### 7.3 Other methods

Method of particular solutions, boundary integral equations, and spectral methods on special geometries are also used, especially when high accuracy is needed for smooth domains.

## 8. Summary

The fixed membrane eigenvalue problem

$$
-\Delta\varphi = \lambda\varphi \ \text{ in } \Omega, \qquad \varphi = 0 \ \text{ on } \partial\Omega,
$$

encodes the normal modes of a clamped drum. Its eigenvalues $0 < \lambda_1 < \lambda_2 \le \cdots \to \infty$ determine the vibration frequencies $\omega_k = c\sqrt{\lambda_k}$, its eigenfunctions form a complete orthonormal basis, and its spectrum is governed by the geometry of $\Omega$ through the Rayleigh principle, monotonicity, the Faber–Krahn bound, and Weyl's law. Explicit solutions exist for rectangles and disks, while general domains require numerical methods such as the finite element method.
