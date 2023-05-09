# Introduction
$G^2$ continuity provides curvature continuity which is important for trajectory planning as discontinuous curvature leads to discontinuous control inputs. This wiki page explains a cubic spline $G^2$ interpolant for planar trajectories.

***Remark:** This page is primarily a rewrite of the first reference with notation and indexing consistent with the Python implementation.*
 
# Interpolation Problem
Given a set of $m+1$ points 
$$p_k \in \mathbb{R}^2, \quad k = 0, 1, ..., m, \quad p_k \neq p_{k+1},$$
the task is to find a cubic $G^2$ spline $\Phi: [a,b] \to \mathbb{R}^2$ composed of $m$ cubic polynomials $\varphi_k: [0,1] \to \mathbb{R}^2$, for $k = 0, 1, ..., m-1$ between each data point (knot). The data is extended by two additional points according to the desired boundary conditions for reasons explained later and the interpolant is valid on the data not including these dummy points.  

The cubic spline is not fully constrained by the position of the end points as there are $4$ remaining degrees of freedom ($2^d$ remaining DoFs in $\mathbb{R}^d$). To remedy this in $\mathbb{R}^2$, consider prescribing both the tangent direction $d_k$ (normalized) and (signed) curvature $\kappa_k$ at each knot:
$$\varphi_k(0) = p_{k+1}, \quad \varphi_k(1) = p_{k+2}, $$
$$\varphi_k'(0) = \eta_{k,0} d_k, \quad \varphi_k'(1) = \eta_{k,1} d_{k+1},$$
$$\kappa(0; k) = \kappa_k, \quad \kappa(1; k) = \kappa_{k+1},$$
where $\eta_{k,j}$ for $j =0,1$ are the tension parameters and the curvature of the spline is defined by
$$\kappa: [0,1] \times \lbrace 0, 1, ..., m-1 \rbrace \ni (t,k) \to \kappa(t;k) := \frac{\varphi_k'(t) \times \varphi_k''(t)}{\Vert \varphi_k'(t) \Vert^3} \in \mathbb{R}.$$

A single cubic polynomial segment will be expressed in the Bezier form with the Bernstein basis polynomials $B_{n,j}(t)$:
$$\varphi_k(t) = \sum_{j=0}^3 b_{k,j} B_{3,j}(t), \qquad B_{n,j}(t) = {n \choose j} t^j (1-t)^{n-j}$$ 
where the expansion coefficients are
$$b_{k,0} = p_{k+1}, \quad b_{k,1} = p_{k+1} + \frac{1}{3} \eta_{k,0} d_{k}, \quad b_{k,2} = p_{k+1} - \frac{1}{3} \eta_{k,1} d_{k+1}, \quad b_{k,3} = p_{k+2}.$$
The curvature constraint at the knots creates the following nonlinear system for the tension parameters:
$$\eta_{k,0}^2 = \frac{6}{\kappa_{k}} \left( D_{k,0} - \frac{\eta_{k,1}}{3} D_{k,2} \right)$$
$$\eta_{k,1}^2 = \frac{6}{\kappa_{k+1}} \left( D_{k,1} - \frac{\eta_{k,0}}{3} D_{k,2} \right)$$
$$D_{k,0} = d_{k} \times \Delta p_{k+1}, \quad D_{k,1} = \Delta p_{k+1} \times d_{k+1}, \quad D_{k,2} = d_{k} \times d_{k+1},$$
$$\Delta p_{k} = p_{k+1} - p_{k}, \quad j = 0, ..., m.$$
The problem of fitting an $G^2$ interpolant becomes establishing conditions on when this system is solvable for positive tension parameters which in turn depends on prescribing appropriate tangent direction and curvature constraints.

To generate shape preserving splines (i.e. without loops and cusps), the tangent directions may be taken from a wedge and parameterized by $\xi_k \in [0,1]$:
$$d_k(\xi_k) = \frac{ (1-\xi_k) \Delta p_{k} + \xi_l \Delta p_{k+1} }{\Vert (1 - \xi_k) \Delta p_{k} + \xi_k \Delta p_{k+1} \Vert}$$

# Collinear Cases
Before addressing the case where $D_{k,j} \neq 0$ for all $j = 0,1,2$, first consider the cases where one of these is zero which simplifies the nonlinear system above.

## Case: $D_{k,j} = 0$ for all $j = 0,1,2$
This case arises only when there is a consecutive subsequence of four or more collinear points. The appropriate interpolant between the two inner points is a simple line as 
$$d_k = \frac{\Delta p_{k+1}}{\Vert \Delta p_{k+1} \Vert} = d_{k+1}.$$
By comparing the expansion coefficients for linear interpolation in the Bernstein basis and the forms given above, the tension parameters are found to be $\eta_{k,0} = \Vert \Delta p_{k+1} \Vert$ and $\eta_{k,1} = -2 \Vert \Delta p_{k+1} \Vert$ which violates the general notion of positive tension; however, in this specific case it is okay. 

## Case: $D_{k,j} \neq 0$ for only one $j = 0,1,2$
Note that if $D_{k,0} = D_{k,1} = 0$, then $D_{k,2} = 0$ as this means that both knot directions are each parallel to the vector between the knots and thus are mutually parallel. Similarly, this transitivity argument implies that if any two $D_{k,j} = 0$ then the third is also zero. Thus all of these cases reduce to the one above.

## Case: $D_{k,2} = 0$
If only $D_{k,2} = 0$, the system becomes uncoupled and one may simply observe that
$$\eta_{k,0} = \sqrt{\frac{6 D_{k,0}}{\kappa_{k}}}, \quad \eta_{k,1} = \sqrt{\frac{6 D_{k,1}}{\kappa_{k+1}}}.$$
Note that $\text{sign}(\kappa_k) = \text{sign}(D_{k,0})$ (which coincides with the sign condition established in later cases) and $\vert \kappa_k \vert > 0$. 

## Case: $D_{k,0} = 0$
If only $D_{k,0} = 0$, a substitution is available to form a quartic root finding problem for $\eta_{k,0}$:
$$\left( \frac{\kappa_k}{2 D_{k,2}} \right)^2 \eta_{k,0}^4 + \left( \frac{2 D_{k,2}}{\kappa_{k+1}} \right) \eta_{k,0} - \frac{6 D_{k,1}}{\kappa_{k+1}} = 0.$$
The quartic is well posed when $D_{k,2}, \kappa_{k+1} \neq 0$ and has a positive root when $\text{sign}(\kappa_{k+1}) = \text{sign}(D_{k,1})$ (which coincides with the above and future constraints when the direction is parameterized by $\xi_k$). This positive root is $\eta_{k,0}$ and the other tension parameter is computed via the substitution used above
$$\eta_{k,1} = - \frac{\kappa_k}{2 D_{k,2}} \eta_{k,0}^2.$$
Note, positive tension requires $\text{sign}(\kappa_k) = - \text{sign}(D_{k,2})$ (which is also consistent with the parameterized directions).

## Case: $D_{k,1} = 0$
This case is essentially the same as above.

# Noncollinear Case
Please see the first reference which details this case extensively.

# References
1. [Interpolation Scheme for Planar Cubic G 2 Spline Curves](https://link.springer.com/article/10.1007/s10440-010-9589-z)
2. [High Accuracy Geometric Hermite Interpolation](https://www.sciencedirect.com/science/article/pii/0167839687900021)