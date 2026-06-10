## Included MATLAB files
* **_gmresir3.m_** is a function that performs GMRES-based iterative refinement in three precisions.

* **_gmres_sd.m, and gmres_dq.m_** are functions that run left-preconditioned GMRES using precisions single/double, and double/quad, resp. Application of the preconditioned coefficient matrix to a vector and the preconditioner to the right-hand-side vector are performed in the higher precision; other computations performed all use the lower precision.  

* **_gmresir_example_half.m, and gmresir_example_single.m_** are example scripts for comparing GMRES-IR (with 3 precisions). 


## Requirements
* The codes have been developed and tested with MATLAB 2025a.
* This code requires chop function to perform half precision computations and 
Advanpix Multiprecision Computing Toolbox for extended precision computations. 
A free trial of Advanpix is available for download from https://www.advanpix.com/.
* If you prefer to not use the Advanpix library, you can use MATLAB's vpa to perform higher precision computations. Note that this is much slower than Advanpix. 
