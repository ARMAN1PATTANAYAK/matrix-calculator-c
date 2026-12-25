/*
 * Matrix Operations Calculator (C11)
 * Supports addition, subtraction, multiplication, scalar scaling, transpose,
 * determinant (up to 6x6 via cofactor expansion), 2x2/3x3 inverse, trace,
 * and matrix property checks (identity, symmetric, skew-symmetric, diagonal).
 */

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define MAX_DIM 10
#define EPS 1e-9

typedef struct {
    int rows;
    int cols;
    double data[MAX_DIM][MAX_DIM];
} Matrix;

static int read_int_in_range(const char *prompt, int min_val, int max_val, int *out) {
    char buf[64];
    char *endptr = NULL;
    long val;

    for (;;) {
        printf("%s", prompt);
        if (fgets(buf, sizeof(buf), stdin) == NULL) {
            return 0;
        }
        val = strtol(buf, &endptr, 10);
        if (endptr != buf) {
            while (*endptr != '\0' && isspace((unsigned char)*endptr)) {
                endptr++;
            }
            if (*endptr == '\0' && val >= min_val && val <= max_val) {
                *out = (int)val;
                return 1;
            }
        }
        printf("Please enter an integer between %d and %d.\n", min_val, max_val);
    }
}

static int read_double(const char *prompt, double *out) {
    char buf[64];
    char *endptr = NULL;
    double val;

    for (;;) {
        printf("%s", prompt);
        if (fgets(buf, sizeof(buf), stdin) == NULL) {
            return 0;
        }
        val = strtod(buf, &endptr);
        if (endptr != buf) {
            while (*endptr != '\0' && isspace((unsigned char)*endptr)) {
                endptr++;
            }
            if (*endptr == '\0' && isfinite(val)) {
                *out = val;
                return 1;
            }
        }
        printf("Please enter a valid number.\n");
    }
}

static int read_matrix(Matrix *m, const char *name, int max_allowed) {
    int r, c;
    char prompt[64];

    printf("\n--- Matrix %s ---\n", name);
    if (!read_int_in_range("Rows: ", 1, max_allowed, &m->rows)) return 0;
    if (!read_int_in_range("Cols: ", 1, max_allowed, &m->cols)) return 0;

    for (r = 0; r < m->rows; r++) {
        for (c = 0; c < m->cols; c++) {
            sprintf(prompt, "%s[%d][%d] = ", name, r + 1, c + 1);
            if (!read_double(prompt, &m->data[r][c])) {
                return 0;
            }
        }
    }
    return 1;
}

static void print_matrix(const Matrix *m, const char *title) {
    int r, c;
    printf("\n%s (%dx%d):\n", title, m->rows, m->cols);
    for (r = 0; r < m->rows; r++) {
        printf("  | ");
        for (c = 0; c < m->cols; c++) {
            double val = fabs(m->data[r][c]) < EPS ? 0.0 : m->data[r][c];
            printf("%8.2f ", val);
        }
        printf("|\n");
    }
}

static void build_minor(const Matrix *src, Matrix *dest, int skip_row, int skip_col) {
    int r, c;
    int dr = 0;
    dest->rows = src->rows - 1;
    dest->cols = src->cols - 1;
    for (r = 0; r < src->rows; r++) {
        int dc = 0;
        if (r == skip_row) continue;
        for (c = 0; c < src->cols; c++) {
            if (c == skip_col) continue;
            dest->data[dr][dc++] = src->data[r][c];
        }
        dr++;
    }
}

static double determinant(const Matrix *m) {
    int c;
    double det = 0.0;

    if (m->rows == 1) {
        return m->data[0][0];
    }
    if (m->rows == 2) {
        return m->data[0][0] * m->data[1][1] - m->data[0][1] * m->data[1][0];
    }
    for (c = 0; c < m->cols; c++) {
        Matrix minor;
        double sign = (c % 2 == 0) ? 1.0 : -1.0;
        build_minor(m, &minor, 0, c);
        det += sign * m->data[0][c] * determinant(&minor);
    }
    return det;
}

static void op_add_or_sub(int subtract) {
    Matrix a, b, res;
    int r, c;

    if (!read_matrix(&a, "A", MAX_DIM) || !read_matrix(&b, "B", MAX_DIM)) return;
    if (a.rows != b.rows || a.cols != b.cols) {
        printf("Error: Matrices must have identical dimensions.\n");
        return;
    }

    res.rows = a.rows;
    res.cols = a.cols;
    for (r = 0; r < a.rows; r++) {
        for (c = 0; c < a.cols; c++) {
            res.data[r][c] = subtract ? (a.data[r][c] - b.data[r][c])
                                      : (a.data[r][c] + b.data[r][c]);
        }
    }
    print_matrix(&res, subtract ? "A - B" : "A + B");
}

static void op_multiply(void) {
    Matrix a, b, res;
    int r, c, k;

    if (!read_matrix(&a, "A", MAX_DIM) || !read_matrix(&b, "B", MAX_DIM)) return;
    if (a.cols != b.rows) {
        printf("Error: Columns of A (%d) must equal rows of B (%d).\n", a.cols, b.rows);
        return;
    }

    res.rows = a.rows;
    res.cols = b.cols;
    for (r = 0; r < res.rows; r++) {
        for (c = 0; c < res.cols; c++) {
            double sum = 0.0;
            for (k = 0; k < a.cols; k++) {
                sum += a.data[r][k] * b.data[k][c];
            }
            res.data[r][c] = sum;
        }
    }
    print_matrix(&res, "A * B");
}

static void op_scalar_multiply(void) {
    Matrix a, res;
    double k;
    int r, c;

    if (!read_matrix(&a, "A", MAX_DIM)) return;
    if (!read_double("Scalar k = ", &k)) return;

    res.rows = a.rows;
    res.cols = a.cols;
    for (r = 0; r < a.rows; r++) {
        for (c = 0; c < a.cols; c++) {
            res.data[r][c] = k * a.data[r][c];
        }
    }
    print_matrix(&res, "k * A");
}

static void op_transpose(void) {
    Matrix a, res;
    int r, c;

    if (!read_matrix(&a, "A", MAX_DIM)) return;
    res.rows = a.cols;
    res.cols = a.rows;
    for (r = 0; r < a.rows; r++) {
        for (c = 0; c < a.cols; c++) {
            res.data[c][r] = a.data[r][c];
        }
    }
    print_matrix(&res, "Transpose (A^T)");
}

static void op_determinant(void) {
    Matrix a;
    if (!read_matrix(&a, "A", 6)) return;
    if (a.rows != a.cols) {
        printf("Error: Determinant is only defined for square matrices.\n");
        return;
    }
    printf("\ndet(A) = %.4f\n", determinant(&a));
}

static void op_inverse(void) {
    Matrix a, inv;
    double det;

    if (!read_matrix(&a, "A", 3)) return;
    if (a.rows != a.cols || (a.rows != 2 && a.rows != 3)) {
        printf("Error: Inverse supports 2x2 and 3x3 square matrices.\n");
        return;
    }

    det = determinant(&a);
    if (fabs(det) < EPS) {
        printf("Error: Matrix is singular (det = 0), inverse does not exist.\n");
        return;
    }

    inv.rows = a.rows;
    inv.cols = a.cols;
    if (a.rows == 2) {
        inv.data[0][0] = a.data[1][1] / det;
        inv.data[0][1] = -a.data[0][1] / det;
        inv.data[1][0] = -a.data[1][0] / det;
        inv.data[1][1] = a.data[0][0] / det;
    } else {
        int r, c;
        for (r = 0; r < 3; r++) {
            for (c = 0; c < 3; c++) {
                Matrix minor;
                double sign = ((r + c) % 2 == 0) ? 1.0 : -1.0;
                build_minor(&a, &minor, r, c);
                /* Transpose while placing cofactor into adjugate/det */
                inv.data[c][r] = (sign * determinant(&minor)) / det;
            }
        }
    }

    printf("\ndet(A) = %.4f\n", det);
    print_matrix(&inv, "Inverse (A^-1)");
}

static void op_properties(void) {
    Matrix a;
    int r, c;
    int is_identity = 1;
    int is_diagonal = 1;
    int is_symmetric = 1;
    int is_skew = 1;
    double trace = 0.0;

    if (!read_matrix(&a, "A", MAX_DIM)) return;
    if (a.rows != a.cols) {
        printf("\nShape: Rectangular (%dx%d)\n", a.rows, a.cols);
        printf("Square-only properties (trace, identity, symmetric) do not apply.\n");
        return;
    }

    for (r = 0; r < a.rows; r++) {
        trace += a.data[r][r];
        for (c = 0; c < a.cols; c++) {
            if (r == c) {
                if (fabs(a.data[r][c] - 1.0) > EPS) is_identity = 0;
                if (fabs(a.data[r][c]) > EPS) is_skew = 0;
            } else {
                if (fabs(a.data[r][c]) > EPS) {
                    is_identity = 0;
                    is_diagonal = 0;
                }
            }
            if (fabs(a.data[r][c] - a.data[c][r]) > EPS) is_symmetric = 0;
            if (fabs(a.data[r][c] + a.data[c][r]) > EPS) is_skew = 0;
        }
    }

    printf("\n--- Properties of A (%dx%d) ---\n", a.rows, a.cols);
    printf("Trace          : %.4f\n", trace);
    printf("Diagonal       : %s\n", is_diagonal ? "Yes" : "No");
    printf("Identity       : %s\n", is_identity ? "Yes" : "No");
    printf("Symmetric      : %s\n", is_symmetric ? "Yes" : "No");
    printf("Skew-symmetric : %s\n", is_skew ? "Yes" : "No");
}

int main(void) {
    int choice;

    for (;;) {
        printf("\n=== Matrix Operations Calculator (C) ===\n");
        printf("1. Matrix Addition (A + B)\n");
        printf("2. Matrix Subtraction (A - B)\n");
        printf("3. Matrix Multiplication (A * B)\n");
        printf("4. Scalar Multiplication (k * A)\n");
        printf("5. Transpose (A^T)\n");
        printf("6. Determinant (up to 6x6)\n");
        printf("7. Inverse (2x2 or 3x3)\n");
        printf("8. Trace & Property Check\n");
        printf("0. Exit\n");

        if (!read_int_in_range("\nEnter choice: ", 0, 8, &choice)) {
            break;
        }

        switch (choice) {
            case 1: op_add_or_sub(0); break;
            case 2: op_add_or_sub(1); break;
            case 3: op_multiply(); break;
            case 4: op_scalar_multiply(); break;
            case 5: op_transpose(); break;
            case 6: op_determinant(); break;
            case 7: op_inverse(); break;
            case 8: op_properties(); break;
            case 0:
                printf("Goodbye!\n");
                return 0;
            default:
                break;
        }
    }

    return 0;
}
