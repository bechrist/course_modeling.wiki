# Introduction
$G^2$ continuity provides curvature continuity which is important for trajectory planning as discontinuous curvature leads to discontinuous control inputs. This wiki page explains a cubic spline $G^2$ interpolant for planar trajectories.

***Remark:** This page is primarily a revision of the first reference with an added skewness parameter and notation consistent with the Python implementation.*
 
# Interpolation Problem
Given a set of $m+1$ points 
$$p_i \in \mathbb{R}^d, \quad i = 0, 1, ..., m, \quad p_i \neq p_{i+1},$$
for $d = 2,3$, the task is to find a quartic $G^2$ spline $\Phi: [a,b] \to \mathbb{R}^2$ composed of $m$ quartic polynomials $\varphi_i: [0,1] \to \mathbb{R}^d$, for $i = 0, 1, ..., m-1$ between each data point (knot). The data is extended by two additional points according to the desired boundary conditions for reasons explained later and the interpolant is valid on the data not including these dummy points.  

The quartic spline is not fully constrained by the position of the end points as there are. To remedy this in $\mathbb{R}^2$, consider prescribing both the tangent direction $d_i$ (normalized) and (signed) curvature $\kappa_i$ at each knot:
$$\varphi_i(0) = p_{i}, \quad \varphi_i(1) = p_{i+1}, $$
$$\varphi_i'(0) = \eta_{i,0} d_i, \quad \varphi_i'(1) = \eta_{i,1} d_{i+1},$$
$$\kappa(0; i) = \kappa_i, \quad \kappa(1; i) = \kappa_{i+1},$$
where $\eta_{i,j}$ for $j =0,1$ are the tension parameters and the curvature of the spline is defined by
$$\kappa: [0,1] \times \lbrace 0, 1, ..., m-1 \rbrace \ni (t,i) \to \kappa(t;i) := \frac{\varphi_i'(t) \times \varphi_i''(t)}{\Vert \varphi_i'(t) \Vert^3} \in \mathbb{R}.$$
There is still a single degree of freedom which allows the curvature to be nullified at either knot of a segment. This parameter will be denoted $s_{i} \in [0,1]$ for "skewness".

A single quartic polynomial segment will be expressed in the Bezier form with the Bernstein basis polynomials $B_{n,j}(t)$:
$$\varphi_i(t) = \sum_{j=0}^4 b_{i,j} B_{4,j}(t), \qquad B_{n,j}(t) = {n \choose j} t^j (1-t)^{n-j}$$ 
where the expansion coefficients are
$$b_{i,0} = p_{i}, \quad b_{i,1} = p_{i} + \frac{1}{4} \eta_{i,0} d_{i}, \quad b_{i,2} = b_{i,1} (1-s_i) + b_{i,3} s_i, \quad b_{i,3} = p_{i+1} - \frac{1}{4} \eta_{i,1} d_{i+1}, \quad b_{i,4} = p_{i+1}.$$

To generate shape preserving splines (i.e. without loops and cusps), the tangent directions may be taken from a wedge and parameterized by $\xi_i \in [0,1]$:
$$d_i(\xi_i) = \frac{ (1-\xi_i) \Delta p_{i} + \xi_i \Delta p_{i+1} }{\Vert (1 - \xi_i) \Delta p_{i} + \xi_i \Delta p_{i+1} \Vert}.$$

## The Tension System
The curvature constraint at the knots creates a nonlinear system for the tension parameters. Towards generating this system, first note that the derivative of a $n$-th order polynomial curve $\psi$ in the Bernstein bases takes the form
$$\psi_i^{(r)}(t) = \frac{n!}{(n-r)!} \sum_{j=0}^{n-r} \left( \Delta^r b_{i,j} \right) B_j^{n-r}(t),$$
where $\Delta^r$ is the $r$-th forward difference operator defined recursively: $\Delta_{j}^{r} = \Delta_{j+1}^{r-1} - \Delta_{j}^{r-1}$. This allows for the first and second derivatives of the quartic trajectory to be nicely expressed as
$$\varphi_i'(t) = 4 \sum_{j=0}^3 (b_{i,j+1} - b_{i,j}) B_j^3(t), \qquad \varphi_i''(t) = 12 \sum_{j=0}^2 (b_{i,j+2} - 2 b_{i,j+1} + b_{i,j}) B_j^2(t).$$
Substituting $t = 0,1$ for the knots and leveraging the orthonormality of the Bernstein basis,
$$\Vert \varphi_i'(0) \Vert = \Vert 4 (b_1- b_0) \Vert = \Vert \eta_{i,0} d_i \Vert = \eta_{i,0},$$
and similarly $\Vert \varphi_i'(1) \Vert = \eta_{i,1}$. Now computing the cross product for the numerator of the curvature,
$$\varphi_i'(0) \times \varphi_i''(0) = \left( \eta_{i,0} d_i \right) \times \left( 12 \left( s \left(b_{i,3} - b_{i,1} \right) - \frac{1}{4} \eta_{i,0} d_{i} \right) \right).$$
Through linearity of the cross product the second term is able to be dropped. Expanding $b_{i,3} - b_{i,1}$,
$$b_{i,3} - b_{i,1} = \left( p_{i+1} - \frac{1}{4} \eta_{i,1} d_{i+1} \right) - \left( p_{i} + \frac{1}{4} \eta_{i,0} d_{i} \right) = \Delta p_i - \frac{1}{4} \left( \eta_{i,0} d_{i} + \eta_{i,1} d_{i+1} \right).$$
Thus, the curvature at $t= 0$ may be expressed
$$\kappa(0; i) = \frac{12s_i}{\eta_{i,0}^2} \left( d_i \times \Delta p_i - \frac{\eta_{i,1}}{4} d_i \times d_{i+1} \right),$$
and similarly for the knot at $t=1$. Applying the knot curvature constraints and rearranging the system for the tension parameters provides:
$$\eta_{i,0}^2 = \frac{12s_i}{\kappa_{i}} \left( D_{i,0} - \frac{\eta_{i,1}}{4} D_{i,2} \right)$$
$$\eta_{i,1}^2 = \frac{12(1-s_i)}{\kappa_{i+1}} \left( D_{i,1} - \frac{\eta_{i,0}}{4} D_{i,2} \right)$$
$$D_{i,0} = d_{i} \times \Delta p_{i}, \quad D_{i,1} = \Delta p_{i} \times d_{i+1}, \quad D_{i,2} = d_{i} \times d_{i+1},$$
The problem of fitting an $G^2$ interpolant becomes establishing conditions on when this system is solvable for positive tension parameters which in turn depends on prescribing appropriate skewness and curvature constraints. 

# Collinear Cases
Before addressing the case where $D_{i,j} \neq 0$ for all $j = 0,1,2$, first consider the cases where one of these is zero which simplifies the nonlinear system above.

## Case: $D_{i,j} = 0$ for all $j = 0,1,2$
This case arises only when there is a consecutive subsequence of four or more collinear points. The appropriate interpolant between the two inner knots is a line as 
$$d_i = \frac{\Delta p_{i}}{\Vert \Delta p_{i} \Vert} = d_{i+1}.$$
This requires that $\kappa_i = \kappa_{i+1} = 0$ which must be enforced. The tension parameters are then also zero: $\eta_{i,0} = \eta_{i,1} = 0$ while the skewness parameter is free and defaults to $s_i = 0.5$.

## Case: $D_{i,j} \neq 0$ for only one $j = 0,1,2$
Note that if $D_{i,0} = D_{i,1} = 0$, then $D_{i,2} = 0$ as this means that both knot directions are each parallel to the vector between the knots and thus are mutually parallel. Similarly, this transitivity argument implies that if any two $D_{i,j} = 0$ then the third is also zero. Thus this is not a feasible case.

## Case: $D_{i,2} = 0$
If only $D_{i,2} = 0$, the system becomes uncoupled and one may simply observe that
$$\eta_{i,0} = \sqrt{\frac{12 s_i D_{i,0}}{\kappa_{i}}}, \quad \eta_{i,1} = \sqrt{\frac{12 (1- s_i) D_{i,1}}{\kappa_{i+1}}}.$$
Note that $\text{sign}(\kappa_i) = \text{sign}(D_{i,0})$ (which coincides with the sign condition established in later cases) and $\vert \kappa_i \vert > 0$. 

## Case: $D_{i,0} = 0$
If only $D_{i,0} = 0$, a substitution is available to form a quartic root finding problem for $\eta_{i,0}$:
$$\left( \frac{\kappa_i}{3 s_i D_{i,2}} \right)^2 \eta_{i,0}^4 + \left( \frac{3 (1-s_i) D_{i,2}}{\kappa_{i+1}} \right) \eta_{i,0} - \frac{12 (1-s_i) D_{i,1}}{\kappa_{i+1}} = 0.$$
The quartic is well posed when $D_{i,2}, \kappa_{i+1} \neq 0$ and has a positive root when $\text{sign}(\kappa_{i+1}) = \text{sign}(D_{i,1})$ (which coincides with the above and future constraints when the direction is parameterized by $\xi_i$). This positive root is $\eta_{i,0}$ and the other tension parameter is computed via the substitution used above
$$\eta_{i,1} = - \frac{\kappa_i}{3 s_i D_{i,2}} \eta_{i,0}^2.$$
Note, positive tension requires $\text{sign}(\kappa_i) = - \text{sign}(D_{i,2})$ (which is also consistent with the parameterized directions).

## Case: $D_{i,1} = 0$
This case is essentially the same as above with the quartic system and substition:
$$\left( \frac{\kappa_{i+1}}{3 (1-s_i) D_{i,2}} \right) \eta_{i,1}^4 + \left( \frac{3 s_i D_{i,2}}{\kappa_i} \right) \eta_{i,1} - \frac{12 s_i D_{i,0}}{\kappa_{i}} = 0,$$
$$\eta_{i,0} = - \frac{\kappa_{i+1}}{3 (1 - s_i) D_{i,2}} \eta_{i,1}^2.$$

# Collinear Adjacent Case
Recall when $D_{i,j} = 0$ for all $j = 0,1,2$, the knot curvature is enforced to be zero. This invokes a constraint on the adjacent spline which shares the knot with zero curvature. The skewness parameter must be set to $0$ if the zero-curvature knot corresponds to $t=0$ and $1$ in the other case. This is the only time the skewness parameter does not default to $0.5$.

# Noncollinear Case
The tension system derived above is very similar to the tension system derived in the first reference. After making the following substitutions:
$$\rho_0 = \frac{1}{4} \eta_{i,0} \frac{D_{i,2}}{D_{i,1}}, \qquad \rho_0 = \frac{1}{4} \eta_{i,1} \frac{D_{i,2}}{D_{i,0}},$$
equation (7) is recovered for 
$$R_0 = \frac{4}{3s_i} \kappa_i \frac{1}{D_{i,0}} \left( \frac{D_{i,1}}{D_{i,2}} \right)^2, \qquad R_1 = \frac{4}{3(1-s_i)} \kappa_{i+1} \frac{1}{D_{i,1}} \left( \frac{D_{i,0}}{D_{i,2}} \right)^2.$$
Please refer to the first reference for the rest of the discussion of this case with the only other relevant modification being
$$K_{i,0} = \frac{3 s_i}{4} \vert D_{i,0} \vert \left( \frac{D_{i,2}}{D_{i,1}} \right)^2, \qquad K_{i,0} = \frac{3 (1-s_i)}{4} \vert D_{i,1} \vert \left( \frac{D_{i,2}}{D_{i,0}} \right)^2.$$

# References
1. [Interpolation Scheme for Planar Cubic G 2 Spline Curves](https://link.springer.com/article/10.1007/s10440-010-9589-z)
2. [High Accuracy Geometric Hermite Interpolation](https://www.sciencedirect.com/science/article/pii/0167839687900021)