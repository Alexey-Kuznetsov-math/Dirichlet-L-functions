# Finding zeros of Dirichlet L-functions on the critical line

These Fortran programs find zeros of Dirichlet $L$-functions and the Riemann zeta function on the critical line $s = 1/2 + it$ for $t > 0$.

In each height interval, the algorithm first counts the zeros in the critical strip using the argument principle. It then brackets zeros on the critical line by detecting sign changes of the corresponding real-valued Hardy function. If the number of sign changes falls short of the count, the algorithm refines the grid. It then uses Newton’s method in quadruple precision to refine each ordinate.

For details of the algorithm and instructions on compiling and running the code, see `README.txt` in the ZIP archive for each complete program.

[Download the zero ordinates](https://kuznetsovmath.ca/critical-zeros-of-dirichlet-l-functions/) I computed for $0 < t < 10^7$.
