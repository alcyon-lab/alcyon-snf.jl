To handle integer arithmetic correctly, this implementation splits the SNF procedure into two distinct stages. Understanding this distinction is crucial for using the library correctly.

### 1. The Raw Form (`D_raw`)
The function `smith_normal_form` performs row and column operations to diagonalize the matrix.
* **Output:** Returns matrices $U$, $V$, and $D_{raw}$.
* **Mathematical Property:** It satisfies the matrix equation:
    $$U \cdot A \cdot V = D_{raw}$$
* **Note:** While diagonal, $D_{raw}$ might not yet satisfy the strict divisibility requirements of the Smith Normal Form (where $d_i | d_{i+1}$). It is the "algebraically correct" result of the transformation matrices.

### 2. The Canonical Form (`D_can`)
The function `canonicalize_diagonal` takes the raw diagonal elements and processes them to produce the **Invariant Factors**.
* **Output:** Returns a diagonal matrix (or vector) $D_{can}$.
* **Mathematical Property:** It ensures the standard SNF divisibility rule:
    $$d_1 \mid d_2 \mid \dots \mid d_r$$


##  Usage

```julia
include("SNF.jl")

# Define an integer matrix
A = [12 18 2; 
     6  12 3; 
     2  3  1]

# 1. Compute the SNF matrices and Raw Diagonal
# This gives you the U and V such that U*A*V = D_raw
U, D_raw, V = smith_normal_form(copy(A))

# 2. Compute the Invariant Factors (Canonical Form)
# This gives you the standard factors d_i where d_i divides d_{i+1}
D_can = canonicalize_diagonal(D_raw)

# Output results
println("Transformation U: ", U)
println("Transformation V: ", V)
println("Raw Diagonal: ", D_raw)       # Matches U*A*V
println("Invariant Factors: ", D_can)  # Matches standard math definition
