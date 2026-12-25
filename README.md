# Matrix Operations Calculator (C11)

A clean, menu-driven **C11** console tool for performing common linear algebra and engineering mathematics matrix operations (up to `10x10`).

## Features

- Matrix addition (`A + B`) and subtraction (`A - B`)
- Matrix multiplication (`A * B`) with dimension checking
- Scalar multiplication (`k * A`)
- Matrix transpose (`A^T`)
- Recursive determinant using cofactor expansion (up to `6x6`)
- Matrix inverse for `2x2` and `3x3` matrices (with singular-matrix protection)
- Trace and property checker (Diagonal, Identity, Symmetric, Skew-symmetric)
- Safe input validation using `fgets()`, `strtol()`, and `strtod()`

## How to Compile and Run

```bash
gcc -std=c11 -Wall -Wextra -o matrix main.c
./matrix
```

On Windows PowerShell:

```powershell
gcc -std=c11 -Wall -Wextra -o matrix.exe main.c
.\matrix.exe
```

## Project Structure

```text
matrix-calculator-c/
├── main.c       # Complete C11 matrix calculator
├── .gitignore
├── LICENSE
└── README.md
```

## What I Learned

- Working with 2D arrays wrapped inside structs
- Implementing recursive cofactor expansion for determinants
- Computing `3x3` matrix inverses via the adjugate matrix
- Avoiding floating-point rounding bugs (`-0.00`) using an epsilon tolerance

## License

MIT License — see [LICENSE](LICENSE).
