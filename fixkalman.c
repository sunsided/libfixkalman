#include <stddef.h>
#include <stdint.h>
#include <assert.h>

#if !defined(FIXMATH_NO_64BIT) && !defined(FIXMATH_NO_ROUNDING) && \
    (defined(__SSE2__) || defined(__aarch64__) || (defined(__ARM_FP) && (__ARM_FP & 8)) || \
     defined(_M_X64) || defined(_M_ARM64))
#include <math.h>
#define FK_USE_HW_SQRT 1
#endif

#include "fixarray.h"
#include "settings.h"

#define EXTERN_INLINE_KALMAN INLINE
#include "fixkalman.h"

/************************************************************************/
/* Internal inline Q16.16 fixed-point helpers                           */
/* Exact bit-for-bit parity with libfixmath / libfixmatrix semantics.   */
/************************************************************************/

HOT STATIC_INLINE fix16_t fk_add(fix16_t a, fix16_t b)
{
#ifdef FIXMATH_NO_OVERFLOW
    return a + b;
#elif defined(__GNUC__) && (__GNUC__ >= 5 || defined(__clang__))
    fix16_t sum;
    return __builtin_add_overflow(a, b, &sum) ? fix16_overflow : sum;
#else
    uint32_t ua = (uint32_t)a;
    uint32_t ub = (uint32_t)b;
    uint32_t sum = ua + ub;
    if (!((ua ^ ub) & 0x80000000u) && ((ua ^ sum) & 0x80000000u))
        return fix16_overflow;
    return (fix16_t)sum;
#endif
}

HOT STATIC_INLINE fix16_t fk_sub(fix16_t a, fix16_t b)
{
#ifdef FIXMATH_NO_OVERFLOW
    return a - b;
#elif defined(__GNUC__) && (__GNUC__ >= 5 || defined(__clang__))
    fix16_t diff;
    return __builtin_sub_overflow(a, b, &diff) ? fix16_overflow : diff;
#else
    uint32_t ua = (uint32_t)a;
    uint32_t ub = (uint32_t)b;
    uint32_t diff = ua - ub;
    if (((ua ^ ub) & 0x80000000u) && ((ua ^ diff) & 0x80000000u))
        return fix16_overflow;
    return (fix16_t)diff;
#endif
}

#ifndef FIXMATH_NO_64BIT

HOT STATIC_INLINE fix16_t fk_round_i64(int64_t sum)
{
#ifndef FIXMATH_NO_OVERFLOW
    if (((uint64_t)(sum >> 47) + 1ULL) > 1ULL)
        return fix16_overflow;
#endif
#ifdef FIXMATH_NO_ROUNDING
    return (fix16_t)(sum >> 16);
#else
    int64_t adj = (sum < 0) ? (sum - 1) : sum;
    return (fix16_t)((adj + 32768) >> 16);
#endif
}

HOT STATIC_INLINE fix16_t fk_dot1(fix16_t a0, fix16_t b0)
{
    return fk_round_i64((int64_t)a0 * (int64_t)b0);
}

HOT STATIC_INLINE fix16_t fk_dot2(fix16_t a0, fix16_t a1, fix16_t b0, fix16_t b1)
{
    uint64_t sum = (uint64_t)((int64_t)a0 * (int64_t)b0)
                 + (uint64_t)((int64_t)a1 * (int64_t)b1);
    return fk_round_i64((int64_t)sum);
}

HOT STATIC_INLINE fix16_t fk_dot3(fix16_t a0, fix16_t a1, fix16_t a2,
                                  fix16_t b0, fix16_t b1, fix16_t b2)
{
    uint64_t sum = (uint64_t)((int64_t)a0 * (int64_t)b0)
                 + (uint64_t)((int64_t)a1 * (int64_t)b1)
                 + (uint64_t)((int64_t)a2 * (int64_t)b2);
    return fk_round_i64((int64_t)sum);
}

HOT STATIC_INLINE fix16_t fk_dot(const fix16_t *a, uint_fast8_t a_stride,
                                 const fix16_t *b, uint_fast8_t b_stride,
                                 uint_fast8_t n)
{
    uint64_t sum = 0;
    while (n--)
    {
        sum += (uint64_t)((int64_t)(*a) * (int64_t)(*b));
        a += a_stride;
        b += b_stride;
    }
    return fk_round_i64((int64_t)sum);
}

#else

HOT STATIC_INLINE fix16_t fk_dot(const fix16_t *a, uint_fast8_t a_stride,
                                 const fix16_t *b, uint_fast8_t b_stride,
                                 uint_fast8_t n)
{
    return fa16_dot(a, a_stride, b, b_stride, n);
}

#endif /* !FIXMATH_NO_64BIT */

HOT STATIC_INLINE fix16_t fk_mul(fix16_t a, fix16_t b)
{
#if !defined(FIXMATH_NO_64BIT) && !defined(FIXMATH_OPTIMIZE_8BIT)
    return fk_round_i64((int64_t)a * (int64_t)b);
#else
    return fix16_mul(a, b);
#endif
}

HOT STATIC_INLINE fix16_t fk_div_fast(fix16_t a, fix16_t b)
{
#if !defined(FIXMATH_NO_64BIT) && !defined(FIXMATH_NO_HARD_DIVISION) && \
    !defined(FIXMATH_OPTIMIZE_8BIT) && !defined(FIXMATH_NO_ROUNDING) && \
    !defined(FIXMATH_NO_OVERFLOW)
    if (b == 0)
        return fix16_minimum;

    uint64_t rem = (a < 0) ? (uint64_t)(-(uint32_t)a) : (uint64_t)(uint32_t)a;
    uint64_t div = (b < 0) ? (uint64_t)(-(uint32_t)b) : (uint64_t)(uint32_t)b;

    if (div < 1048576ULL && (rem << 17) < (div << 31))
    {
        uint64_t q = (rem << 17) / div;
        fix16_t r = (fix16_t)((q + 1ULL) >> 1);
        return ((a ^ b) < 0) ? -r : r;
    }
#endif
    return fix16_div(a, b);
}

HOT STATIC_INLINE fix16_t fk_sqrt_nonneg_fast(fix16_t s0)
{
    if (s0 <= 0)
        return 0;

#ifdef FK_USE_HW_SQRT
    uint64_t n = ((uint64_t)(uint32_t)s0) << 16;
    uint64_t r = (uint64_t)sqrt((double)n);
    if (r >= 1ULL && r < 33554432ULL)
    {
        uint64_t lo = (r - 1ULL) * r;
        uint64_t hi = r * (r + 1ULL);
        if (lo < n && n <= hi)
            return (fix16_t)r;
        uint64_t r1 = r + 1ULL;
        if (hi < n && n <= r1 * (r1 + 1ULL))
            return (fix16_t)r1;
    }
#endif
    return fix16_sqrt(s0);
}

// Calculates dest = A + B * s
HOT NONNULL
STATIC_INLINE void mf16_add_scaled(mf16 *dest, const mf16 *RESTRICT a, const mf16 *RESTRICT b, const fix16_t s)
{
    int row, column;

    if (dest->columns != a->columns || dest->rows != a->rows)
        dest->errors |= FIXMATRIX_DIMERR;

    if (a->columns != b->columns || a->rows != b->rows)
        dest->errors |= FIXMATRIX_DIMERR;

    for (row = 0; row < dest->rows; row++)
    {
        for (column = 0; column < dest->columns; column++)
        {
            const fix16_t scaled = fk_mul(b->data[row][column], s);
            fix16_t sum = fk_add(a->data[row][column], scaled);

#ifndef FIXMATH_NO_OVERFLOW
            if (sum == fix16_overflow)
                dest->errors |= FIXMATRIX_OVERFLOW;
#endif

            dest->data[row][column] = sum;
        }
    }
}

// Calculates dest = (A + B) * s
HOT NONNULL
STATIC_INLINE void mf16_add_and_scale(mf16 *dest, const mf16 *RESTRICT a, const mf16 *RESTRICT b, const fix16_t s)
{
    int row, column;

    if (dest->columns != a->columns || dest->rows != a->rows)
        dest->errors |= FIXMATRIX_DIMERR;

    if (a->columns != b->columns || a->rows != b->rows)
        dest->errors |= FIXMATRIX_DIMERR;

    for (row = 0; row < dest->rows; row++)
    {
        for (column = 0; column < dest->columns; column++)
        {
            const fix16_t unscaled = fk_add(a->data[row][column], b->data[row][column]);
            fix16_t sum = fk_mul(unscaled, s);

#ifndef FIXMATH_NO_OVERFLOW
            if (sum == fix16_overflow)
                dest->errors |= FIXMATRIX_OVERFLOW;
#endif

            dest->data[row][column] = sum;
        }
    }
}

// Calculates dest = dest + A * B
HOT NONNULL 
STATIC_INLINE void mf16_mul_add(mf16 *dest, const mf16 *RESTRICT a, const mf16 *RESTRICT b)
{
    int row, column;
    const int 
        acolumns = a->columns,
        drows = dest->rows, 
        dcolumns = dest->columns;

    // If dest and input matrices alias, we have to use a temp matrix.
    mf16 tmp;
    fa16_unalias(dest, (void**)&a, (void**)&b, &tmp, sizeof(tmp));

    dest->errors = a->errors | b->errors;

    if (a->columns != b->rows)
        dest->errors |= FIXMATRIX_DIMERR;

    dest->rows = a->rows;
    dest->columns = b->columns;

    for (row = drows-1; row >= 0; --row)
    {
        const fix16_t *aptr = &a->data[row][0];
        const fix16_t *bptr = &b->data[0][0];
        fix16_t *rowptr = &dest->data[row][0];

        for (column = dcolumns-1; column >= 0; --column)
        {
            fix16_t value = fk_dot(
                aptr, 1,
                bptr + column, FIXMATRIX_MAX_SIZE,
                (uint_fast8_t)acolumns);
            
            // fetch and modify current value
            rowptr[column] = fk_add(rowptr[column], value);

#ifndef FIXMATH_NO_OVERFLOW
            // test for overflows
            if (rowptr[column] == fix16_overflow)
                dest->errors |= FIXMATRIX_OVERFLOW;
#endif
        }
    }
}

// Calculates dest = dest +/- A * B
HOT NONNULL 
STATIC_INLINE void mf16_mul_sub(mf16 *dest, const mf16 *RESTRICT a, const mf16 *RESTRICT b)
{
    int row, column;
    const int
        acolumns = a->columns,
        drows = dest->rows,
        dcolumns = dest->columns;

    // If dest and input matrices alias, we have to use a temp matrix.
    mf16 tmp;
    fa16_unalias(dest, (void**)&a, (void**)&b, &tmp, sizeof(tmp));

    dest->errors = a->errors | b->errors;

    if (a->columns != b->rows)
        dest->errors |= FIXMATRIX_DIMERR;

    dest->rows = a->rows;
    dest->columns = b->columns;

    for (row = drows - 1; row >= 0; --row)
    {
        const fix16_t *aptr = &a->data[row][0];
        const fix16_t *bptr = &b->data[0][0];
        fix16_t *rowptr = &dest->data[row][0];

        for (column = dcolumns - 1; column >= 0; --column)
        {
            fix16_t value = fk_dot(
                aptr, 1,
                bptr + column, FIXMATRIX_MAX_SIZE,
                (uint_fast8_t)acolumns);

            // fetch and modify current value
            rowptr[column] = fk_sub(rowptr[column], value);

#ifndef FIXMATH_NO_OVERFLOW
            // test for overflows
            if (rowptr[column] == fix16_overflow)
                dest->errors |= FIXMATRIX_OVERFLOW;
#endif
        }
    }
}

// Calculates dest = dest + (A * B) * s
HOT NONNULL
STATIC_INLINE void mf16_mul_add_scaled(mf16 *dest, const mf16 *RESTRICT a, const mf16 *RESTRICT b, const fix16_t scale)
{
    int row, column;
    const int
        acolumns = a->columns,
        drows = dest->rows,
        dcolumns = dest->columns;

    // If dest and input matrices alias, we have to use a temp matrix.
    mf16 tmp;
    fa16_unalias(dest, (void**)&a, (void**)&b, &tmp, sizeof(tmp));

    dest->errors = a->errors | b->errors;

    if (a->columns != b->rows)
        dest->errors |= FIXMATRIX_DIMERR;

    dest->rows = a->rows;
    dest->columns = b->columns;

    for (row = drows - 1; row >= 0; --row)
    {
        const fix16_t *aptr = &a->data[row][0];
        const fix16_t *bptr = &b->data[0][0];
        fix16_t *rowptr = &dest->data[row][0];

        for (column = dcolumns - 1; column >= 0; --column)
        {
            fix16_t value = fk_dot(
                aptr, 1,
                bptr + column, FIXMATRIX_MAX_SIZE,
                (uint_fast8_t)acolumns);

            // fetch and modify current value
            rowptr[column] = fk_add(rowptr[column], fk_mul(value, scale));

#ifndef FIXMATH_NO_OVERFLOW
            // test for overflows
            if (rowptr[column] == fix16_overflow)
                dest->errors |= FIXMATRIX_OVERFLOW;
#endif
        }
    }
}

HOT NONNULL
STATIC_INLINE void mf16_mul_and_scale(mf16 *dest, const mf16 *RESTRICT a, const mf16 *RESTRICT b, const fix16_t scalar)
{
    int row, column;
    const int
        acolumns = a->columns,
        drows = dest->rows,
        dcolumns = dest->columns;

    // If dest and input matrices alias, we have to use a temp matrix.
    mf16 tmp;
    fa16_unalias(dest, (void**)&a, (void**)&b, &tmp, sizeof(tmp));

    dest->errors = a->errors | b->errors;

    if (a->columns != b->rows)
        dest->errors |= FIXMATRIX_DIMERR;

    dest->rows = a->rows;
    dest->columns = b->columns;

    for (row = drows - 1; row >= 0; --row)
    {
        const fix16_t *aptr = &a->data[row][0];
        const fix16_t *bptr = &b->data[0][0];
        fix16_t *rowptr = &dest->data[row][0];

        for (column = dcolumns - 1; column >= 0; --column)
        {
            fix16_t value = fk_dot(
                aptr, 1,
                bptr + column, FIXMATRIX_MAX_SIZE,
                (uint_fast8_t)acolumns);

            // modify and set current value
            rowptr[column] = fk_mul(value, scalar);

#ifndef FIXMATH_NO_OVERFLOW
            // test for overflows
            if (rowptr[column] == fix16_overflow)
                dest->errors |= FIXMATRIX_OVERFLOW;
#endif
        }
    }
}

/*!
* \brief Calculates A*B*A' without redundant full-matrix aliasing copies
*/
HOT NONNULL
STATIC_INLINE void mf16_mul_abat(mf16 *dest, const mf16 *a, const mf16 *b)
{
    mf16 ab;
    mf16 a_copy;
    const mf16 *a_in = a;
    int row, column;
    const int arows = a->rows;
    const int acols = a->columns;
    const int bcols = b->columns;

    if (dest == a)
    {
        a_copy = *a;
        a_in = &a_copy;
    }

    ab.errors = a->errors | b->errors;
    if (a->columns != b->rows)
        ab.errors |= FIXMATRIX_DIMERR;
    ab.rows = a->rows;
    ab.columns = b->columns;

    for (row = 0; row < arows; ++row)
    {
        const fix16_t *aptr = &a->data[row][0];
        const fix16_t *bptr = &b->data[0][0];
        fix16_t *abrow = &ab.data[row][0];
        for (column = 0; column < bcols; ++column)
        {
            fix16_t val = fk_dot(aptr, 1, bptr + column, FIXMATRIX_MAX_SIZE, (uint_fast8_t)acols);
            abrow[column] = val;
#ifndef FIXMATH_NO_OVERFLOW
            if (val == fix16_overflow)
                ab.errors |= FIXMATRIX_OVERFLOW;
#endif
        }
    }

    dest->errors = ab.errors | a_in->errors;
    if (ab.columns != a_in->columns)
        dest->errors |= FIXMATRIX_DIMERR;
    dest->rows = ab.rows;
    dest->columns = a_in->rows;

    for (row = 0; row < arows; ++row)
    {
        const fix16_t *abrow = &ab.data[row][0];
        fix16_t *drow = &dest->data[row][0];
        for (column = 0; column < arows; ++column)
        {
            fix16_t val = fk_dot(abrow, 1, &a_in->data[column][0], 1, (uint_fast8_t)bcols);
            drow[column] = val;
#ifndef FIXMATH_NO_OVERFLOW
            if (val == fix16_overflow)
                dest->errors |= FIXMATRIX_OVERFLOW;
#endif
        }
    }
}


/*!
* \brief Calculates A*B*A' * scalar
*/
HOT NONNULL
STATIC_INLINE void mf16_mul_abat_s(mf16 *dest, const mf16 *a, const mf16 *b, fix16_t scalar)
{
    mf16_mul_bt(dest, b, a);                        // dest = B * A'
    mf16_mul_and_scale(dest, a, dest, scalar);      // dest = A * dest * scalar
}

/*!
* \brief Calculates dest += A*B*A'
*/
HOT NONNULL
STATIC_INLINE void mf16_mul_abat_add(mf16 *dest, const mf16 *a, const mf16 *b)
{
    mf16 bat;
    int row, column;
    const int brows = b->rows;
    const int bcols = b->columns;
    const int arows = a->rows;

    bat.errors = b->errors | a->errors;
    if (b->columns != a->columns)
        bat.errors |= FIXMATRIX_DIMERR;
    bat.rows = b->rows;
    bat.columns = a->rows;

    for (row = 0; row < brows; ++row)
    {
        const fix16_t *bptr = &b->data[row][0];
        fix16_t *batrow = &bat.data[row][0];
        for (column = 0; column < arows; ++column)
        {
            fix16_t val = fk_dot(bptr, 1, &a->data[column][0], 1, (uint_fast8_t)bcols);
            batrow[column] = val;
#ifndef FIXMATH_NO_OVERFLOW
            if (val == fix16_overflow)
                bat.errors |= FIXMATRIX_OVERFLOW;
#endif
        }
    }

    mf16_mul_add(dest, a, &bat);                    // dest += A * (B * A')
}

#ifdef FIXMATH_NO_OVERFLOW
#define FK_MARK_OVF(err, val) ((void)(val))
#else
#define FK_MARK_OVF(err, val) do { if ((val) == fix16_overflow) (err) |= FIXMATRIX_OVERFLOW; } while (0)
#endif

#ifndef FIXMATH_NO_64BIT

HOT
STATIC_INLINE void fk_predict_P_2x2(mf16 *RESTRICT P, const mf16 *RESTRICT A, const mf16 *RESTRICT Q)
{
    const fix16_t a00 = A->data[0][0], a01 = A->data[0][1];
    const fix16_t a10 = A->data[1][0], a11 = A->data[1][1];
    const fix16_t p00 = P->data[0][0], p01 = P->data[0][1];
    const fix16_t p10 = P->data[1][0], p11 = P->data[1][1];
    uint8_t err = A->errors | P->errors | (Q ? Q->errors : 0);

    fix16_t ap0 = fk_dot2(a00, a01, p00, p10);
    fix16_t ap1 = fk_dot2(a00, a01, p01, p11);
    FK_MARK_OVF(err, ap0);
    FK_MARK_OVF(err, ap1);
    fix16_t np00 = fk_dot2(ap0, ap1, a00, a01);
    fix16_t np01 = fk_dot2(ap0, ap1, a10, a11);
    FK_MARK_OVF(err, np00);
    FK_MARK_OVF(err, np01);
    if (Q)
    {
        np00 = fk_add(np00, Q->data[0][0]);
        np01 = fk_add(np01, Q->data[0][1]);
        FK_MARK_OVF(err, np00);
        FK_MARK_OVF(err, np01);
    }
    P->data[0][0] = np00;
    P->data[0][1] = np01;

    ap0 = fk_dot2(a10, a11, p00, p10);
    ap1 = fk_dot2(a10, a11, p01, p11);
    FK_MARK_OVF(err, ap0);
    FK_MARK_OVF(err, ap1);
    fix16_t np10 = fk_dot2(ap0, ap1, a00, a01);
    fix16_t np11 = fk_dot2(ap0, ap1, a10, a11);
    FK_MARK_OVF(err, np10);
    FK_MARK_OVF(err, np11);
    if (Q)
    {
        np10 = fk_add(np10, Q->data[1][0]);
        np11 = fk_add(np11, Q->data[1][1]);
        FK_MARK_OVF(err, np10);
        FK_MARK_OVF(err, np11);
    }
    P->data[1][0] = np10;
    P->data[1][1] = np11;
    P->errors = err;
}

HOT
STATIC_INLINE void fk_predict_P_3x3(mf16 *RESTRICT P, const mf16 *RESTRICT A, const mf16 *RESTRICT Q)
{
    const fix16_t a00 = A->data[0][0], a01 = A->data[0][1], a02 = A->data[0][2];
    const fix16_t a10 = A->data[1][0], a11 = A->data[1][1], a12 = A->data[1][2];
    const fix16_t a20 = A->data[2][0], a21 = A->data[2][1], a22 = A->data[2][2];
    const fix16_t p00 = P->data[0][0], p01 = P->data[0][1], p02 = P->data[0][2];
    const fix16_t p10 = P->data[1][0], p11 = P->data[1][1], p12 = P->data[1][2];
    const fix16_t p20 = P->data[2][0], p21 = P->data[2][1], p22 = P->data[2][2];
    uint8_t err = A->errors | P->errors | (Q ? Q->errors : 0);

    fix16_t ap0 = fk_dot3(a00, a01, a02, p00, p10, p20);
    fix16_t ap1 = fk_dot3(a00, a01, a02, p01, p11, p21);
    fix16_t ap2 = fk_dot3(a00, a01, a02, p02, p12, p22);
    FK_MARK_OVF(err, ap0);
    FK_MARK_OVF(err, ap1);
    FK_MARK_OVF(err, ap2);
    fix16_t np00 = fk_dot3(ap0, ap1, ap2, a00, a01, a02);
    fix16_t np01 = fk_dot3(ap0, ap1, ap2, a10, a11, a12);
    fix16_t np02 = fk_dot3(ap0, ap1, ap2, a20, a21, a22);
    FK_MARK_OVF(err, np00);
    FK_MARK_OVF(err, np01);
    FK_MARK_OVF(err, np02);
    if (Q)
    {
        np00 = fk_add(np00, Q->data[0][0]);
        np01 = fk_add(np01, Q->data[0][1]);
        np02 = fk_add(np02, Q->data[0][2]);
        FK_MARK_OVF(err, np00);
        FK_MARK_OVF(err, np01);
        FK_MARK_OVF(err, np02);
    }
    P->data[0][0] = np00;
    P->data[0][1] = np01;
    P->data[0][2] = np02;

    ap0 = fk_dot3(a10, a11, a12, p00, p10, p20);
    ap1 = fk_dot3(a10, a11, a12, p01, p11, p21);
    ap2 = fk_dot3(a10, a11, a12, p02, p12, p22);
    FK_MARK_OVF(err, ap0);
    FK_MARK_OVF(err, ap1);
    FK_MARK_OVF(err, ap2);
    fix16_t np10 = fk_dot3(ap0, ap1, ap2, a00, a01, a02);
    fix16_t np11 = fk_dot3(ap0, ap1, ap2, a10, a11, a12);
    fix16_t np12 = fk_dot3(ap0, ap1, ap2, a20, a21, a22);
    FK_MARK_OVF(err, np10);
    FK_MARK_OVF(err, np11);
    FK_MARK_OVF(err, np12);
    if (Q)
    {
        np10 = fk_add(np10, Q->data[1][0]);
        np11 = fk_add(np11, Q->data[1][1]);
        np12 = fk_add(np12, Q->data[1][2]);
        FK_MARK_OVF(err, np10);
        FK_MARK_OVF(err, np11);
        FK_MARK_OVF(err, np12);
    }
    P->data[1][0] = np10;
    P->data[1][1] = np11;
    P->data[1][2] = np12;

    ap0 = fk_dot3(a20, a21, a22, p00, p10, p20);
    ap1 = fk_dot3(a20, a21, a22, p01, p11, p21);
    ap2 = fk_dot3(a20, a21, a22, p02, p12, p22);
    FK_MARK_OVF(err, ap0);
    FK_MARK_OVF(err, ap1);
    FK_MARK_OVF(err, ap2);
    fix16_t np20 = fk_dot3(ap0, ap1, ap2, a00, a01, a02);
    fix16_t np21 = fk_dot3(ap0, ap1, ap2, a10, a11, a12);
    fix16_t np22 = fk_dot3(ap0, ap1, ap2, a20, a21, a22);
    FK_MARK_OVF(err, np20);
    FK_MARK_OVF(err, np21);
    FK_MARK_OVF(err, np22);
    if (Q)
    {
        np20 = fk_add(np20, Q->data[2][0]);
        np21 = fk_add(np21, Q->data[2][1]);
        np22 = fk_add(np22, Q->data[2][2]);
        FK_MARK_OVF(err, np20);
        FK_MARK_OVF(err, np21);
        FK_MARK_OVF(err, np22);
    }
    P->data[2][0] = np20;
    P->data[2][1] = np21;
    P->data[2][2] = np22;
    P->errors = err;
}

HOT NONNULL
STATIC_INLINE void fk_correct_2x1(mf16 *RESTRICT x, mf16 *RESTRICT P,
                                  const mf16 *RESTRICT H, const mf16 *RESTRICT R,
                                  const mf16 *RESTRICT z)
{
    const fix16_t x0 = x->data[0][0], x1 = x->data[1][0];
    const fix16_t p00 = P->data[0][0], p01 = P->data[0][1];
    const fix16_t p10 = P->data[1][0], p11 = P->data[1][1];
    const fix16_t h0 = H->data[0][0], h1 = H->data[0][1];
    const fix16_t r0 = R->data[0][0];
    const fix16_t z0 = z->data[0][0];

    uint8_t s_err = 0;
    uint8_t x_err = 0;
    uint8_t p_err = 0;

    fix16_t hx = fk_dot2(h0, h1, x0, x1);
    FK_MARK_OVF(x_err, hx);
    fix16_t y0 = fk_sub(z0, hx);
    FK_MARK_OVF(x_err, y0);

    fix16_t hp0 = fk_dot2(h0, h1, p00, p10);
    fix16_t hp1 = fk_dot2(h0, h1, p01, p11);
    FK_MARK_OVF(s_err, hp0);
    FK_MARK_OVF(s_err, hp1);
    fix16_t hpht = fk_dot2(hp0, hp1, h0, h1);
    FK_MARK_OVF(s_err, hpht);
    fix16_t s0 = fk_add(r0, hpht);
    FK_MARK_OVF(s_err, s0);

    if (s0 < 0)
    {
        if (s0 < -65)
            s_err |= FIXMATRIX_NEGATIVE;
        s0 = 0;
    }
    fix16_t l0 = fk_sqrt_nonneg_fast(s0);
    fix16_t tmp0 = fk_div_fast(fix16_one, l0);
    fix16_t s_inv = fk_div_fast(tmp0, l0);

    fix16_t pht0 = fk_dot2(p00, p01, h0, h1);
    fix16_t pht1 = fk_dot2(p10, p11, h0, h1);
    FK_MARK_OVF(s_err, pht0);
    FK_MARK_OVF(s_err, pht1);
    fix16_t k0 = fk_dot1(pht0, s_inv);
    fix16_t k1 = fk_dot1(pht1, s_inv);
    FK_MARK_OVF(s_err, k0);
    FK_MARK_OVF(s_err, k1);

    fix16_t nx0 = fk_add(x0, fk_dot1(k0, y0));
    fix16_t nx1 = fk_add(x1, fk_dot1(k1, y0));
    FK_MARK_OVF(x_err, nx0);
    FK_MARK_OVF(x_err, nx1);
    x->data[0][0] = nx0;
    x->data[1][0] = nx1;
    x->errors = x_err | s_err;

#ifndef KALMAN_JOSEPH_FORM
    p_err = s_err;
    fix16_t np00 = fk_sub(p00, fk_dot1(k0, hp0));
    fix16_t np01 = fk_sub(p01, fk_dot1(k0, hp1));
    fix16_t np10 = fk_sub(p10, fk_dot1(k1, hp0));
    fix16_t np11 = fk_sub(p11, fk_dot1(k1, hp1));
    FK_MARK_OVF(p_err, np00);
    FK_MARK_OVF(p_err, np01);
    FK_MARK_OVF(p_err, np10);
    FK_MARK_OVF(p_err, np11);
    P->data[0][0] = np00;
    P->data[0][1] = np01;
    P->data[1][0] = np10;
    P->data[1][1] = np11;
    P->errors = p_err;
#else
    p_err = s_err;
    fix16_t t00 = fk_sub(fix16_one, fk_dot1(k0, h0));
    fix16_t t01 = fk_sub(0,         fk_dot1(k0, h1));
    fix16_t t10 = fk_sub(0,         fk_dot1(k1, h0));
    fix16_t t11 = fk_sub(fix16_one, fk_dot1(k1, h1));
    FK_MARK_OVF(p_err, t00);
    FK_MARK_OVF(p_err, t01);
    FK_MARK_OVF(p_err, t10);
    FK_MARK_OVF(p_err, t11);

    fix16_t rkt0 = fk_dot1(r0, k0);
    fix16_t rkt1 = fk_dot1(r0, k1);
    FK_MARK_OVF(p_err, rkt0);
    FK_MARK_OVF(p_err, rkt1);

    fix16_t tp0 = fk_dot2(t00, t01, p00, p10);
    fix16_t tp1 = fk_dot2(t00, t01, p01, p11);
    FK_MARK_OVF(p_err, tp0);
    FK_MARK_OVF(p_err, tp1);
    fix16_t np00 = fk_add(fk_dot2(tp0, tp1, t00, t01), fk_dot1(k0, rkt0));
    fix16_t np01 = fk_add(fk_dot2(tp0, tp1, t10, t11), fk_dot1(k0, rkt1));
    FK_MARK_OVF(p_err, np00);
    FK_MARK_OVF(p_err, np01);
    P->data[0][0] = np00;
    P->data[0][1] = np01;

    tp0 = fk_dot2(t10, t11, p00, p10);
    tp1 = fk_dot2(t10, t11, p01, p11);
    FK_MARK_OVF(p_err, tp0);
    FK_MARK_OVF(p_err, tp1);
    fix16_t np10 = fk_add(fk_dot2(tp0, tp1, t00, t01), fk_dot1(k1, rkt0));
    fix16_t np11 = fk_add(fk_dot2(tp0, tp1, t10, t11), fk_dot1(k1, rkt1));
    FK_MARK_OVF(p_err, np10);
    FK_MARK_OVF(p_err, np11);
    P->data[1][0] = np10;
    P->data[1][1] = np11;
    P->errors = p_err;
#endif
}

HOT NONNULL
STATIC_INLINE void fk_correct_3x1(mf16 *RESTRICT x, mf16 *RESTRICT P,
                                  const mf16 *RESTRICT H, const mf16 *RESTRICT R,
                                  const mf16 *RESTRICT z)
{
    const fix16_t x0 = x->data[0][0], x1 = x->data[1][0], x2 = x->data[2][0];
    const fix16_t p00 = P->data[0][0], p01 = P->data[0][1], p02 = P->data[0][2];
    const fix16_t p10 = P->data[1][0], p11 = P->data[1][1], p12 = P->data[1][2];
    const fix16_t p20 = P->data[2][0], p21 = P->data[2][1], p22 = P->data[2][2];
    const fix16_t h0 = H->data[0][0], h1 = H->data[0][1], h2 = H->data[0][2];
    const fix16_t r0 = R->data[0][0];
    const fix16_t z0 = z->data[0][0];

    uint8_t s_err = 0;
    uint8_t x_err = 0;
    uint8_t p_err = 0;

    fix16_t hx = fk_dot3(h0, h1, h2, x0, x1, x2);
    FK_MARK_OVF(x_err, hx);
    fix16_t y0 = fk_sub(z0, hx);
    FK_MARK_OVF(x_err, y0);

    fix16_t hp0 = fk_dot3(h0, h1, h2, p00, p10, p20);
    fix16_t hp1 = fk_dot3(h0, h1, h2, p01, p11, p21);
    fix16_t hp2 = fk_dot3(h0, h1, h2, p02, p12, p22);
    FK_MARK_OVF(s_err, hp0);
    FK_MARK_OVF(s_err, hp1);
    FK_MARK_OVF(s_err, hp2);
    fix16_t hpht = fk_dot3(hp0, hp1, hp2, h0, h1, h2);
    FK_MARK_OVF(s_err, hpht);
    fix16_t s0 = fk_add(r0, hpht);
    FK_MARK_OVF(s_err, s0);

    if (s0 < 0)
    {
        if (s0 < -65)
            s_err |= FIXMATRIX_NEGATIVE;
        s0 = 0;
    }
    fix16_t l0 = fk_sqrt_nonneg_fast(s0);
    fix16_t tmp0 = fk_div_fast(fix16_one, l0);
    fix16_t s_inv = fk_div_fast(tmp0, l0);

    fix16_t pht0 = fk_dot3(p00, p01, p02, h0, h1, h2);
    fix16_t pht1 = fk_dot3(p10, p11, p12, h0, h1, h2);
    fix16_t pht2 = fk_dot3(p20, p21, p22, h0, h1, h2);
    FK_MARK_OVF(s_err, pht0);
    FK_MARK_OVF(s_err, pht1);
    FK_MARK_OVF(s_err, pht2);
    fix16_t k0 = fk_dot1(pht0, s_inv);
    fix16_t k1 = fk_dot1(pht1, s_inv);
    fix16_t k2 = fk_dot1(pht2, s_inv);
    FK_MARK_OVF(s_err, k0);
    FK_MARK_OVF(s_err, k1);
    FK_MARK_OVF(s_err, k2);

    fix16_t nx0 = fk_add(x0, fk_dot1(k0, y0));
    fix16_t nx1 = fk_add(x1, fk_dot1(k1, y0));
    fix16_t nx2 = fk_add(x2, fk_dot1(k2, y0));
    FK_MARK_OVF(x_err, nx0);
    FK_MARK_OVF(x_err, nx1);
    FK_MARK_OVF(x_err, nx2);
    x->data[0][0] = nx0;
    x->data[1][0] = nx1;
    x->data[2][0] = nx2;
    x->errors = x_err | s_err;

#ifndef KALMAN_JOSEPH_FORM
    p_err = s_err;
    fix16_t np00 = fk_sub(p00, fk_dot1(k0, hp0));
    fix16_t np01 = fk_sub(p01, fk_dot1(k0, hp1));
    fix16_t np02 = fk_sub(p02, fk_dot1(k0, hp2));
    fix16_t np10 = fk_sub(p10, fk_dot1(k1, hp0));
    fix16_t np11 = fk_sub(p11, fk_dot1(k1, hp1));
    fix16_t np12 = fk_sub(p12, fk_dot1(k1, hp2));
    fix16_t np20 = fk_sub(p20, fk_dot1(k2, hp0));
    fix16_t np21 = fk_sub(p21, fk_dot1(k2, hp1));
    fix16_t np22 = fk_sub(p22, fk_dot1(k2, hp2));
    FK_MARK_OVF(p_err, np00);
    FK_MARK_OVF(p_err, np01);
    FK_MARK_OVF(p_err, np02);
    FK_MARK_OVF(p_err, np10);
    FK_MARK_OVF(p_err, np11);
    FK_MARK_OVF(p_err, np12);
    FK_MARK_OVF(p_err, np20);
    FK_MARK_OVF(p_err, np21);
    FK_MARK_OVF(p_err, np22);
    P->data[0][0] = np00; P->data[0][1] = np01; P->data[0][2] = np02;
    P->data[1][0] = np10; P->data[1][1] = np11; P->data[1][2] = np12;
    P->data[2][0] = np20; P->data[2][1] = np21; P->data[2][2] = np22;
    P->errors = p_err;
#else
    p_err = s_err;
    fix16_t t00 = fk_sub(fix16_one, fk_dot1(k0, h0));
    fix16_t t01 = fk_sub(0,         fk_dot1(k0, h1));
    fix16_t t02 = fk_sub(0,         fk_dot1(k0, h2));
    fix16_t t10 = fk_sub(0,         fk_dot1(k1, h0));
    fix16_t t11 = fk_sub(fix16_one, fk_dot1(k1, h1));
    fix16_t t12 = fk_sub(0,         fk_dot1(k1, h2));
    fix16_t t20 = fk_sub(0,         fk_dot1(k2, h0));
    fix16_t t21 = fk_sub(0,         fk_dot1(k2, h1));
    fix16_t t22 = fk_sub(fix16_one, fk_dot1(k2, h2));
    FK_MARK_OVF(p_err, t00); FK_MARK_OVF(p_err, t01); FK_MARK_OVF(p_err, t02);
    FK_MARK_OVF(p_err, t10); FK_MARK_OVF(p_err, t11); FK_MARK_OVF(p_err, t12);
    FK_MARK_OVF(p_err, t20); FK_MARK_OVF(p_err, t21); FK_MARK_OVF(p_err, t22);

    fix16_t rkt0 = fk_dot1(r0, k0);
    fix16_t rkt1 = fk_dot1(r0, k1);
    fix16_t rkt2 = fk_dot1(r0, k2);
    FK_MARK_OVF(p_err, rkt0);
    FK_MARK_OVF(p_err, rkt1);
    FK_MARK_OVF(p_err, rkt2);

    fix16_t tp0 = fk_dot3(t00, t01, t02, p00, p10, p20);
    fix16_t tp1 = fk_dot3(t00, t01, t02, p01, p11, p21);
    fix16_t tp2 = fk_dot3(t00, t01, t02, p02, p12, p22);
    FK_MARK_OVF(p_err, tp0); FK_MARK_OVF(p_err, tp1); FK_MARK_OVF(p_err, tp2);
    fix16_t np00 = fk_add(fk_dot3(tp0, tp1, tp2, t00, t01, t02), fk_dot1(k0, rkt0));
    fix16_t np01 = fk_add(fk_dot3(tp0, tp1, tp2, t10, t11, t12), fk_dot1(k0, rkt1));
    fix16_t np02 = fk_add(fk_dot3(tp0, tp1, tp2, t20, t21, t22), fk_dot1(k0, rkt2));
    FK_MARK_OVF(p_err, np00); FK_MARK_OVF(p_err, np01); FK_MARK_OVF(p_err, np02);
    P->data[0][0] = np00; P->data[0][1] = np01; P->data[0][2] = np02;

    tp0 = fk_dot3(t10, t11, t12, p00, p10, p20);
    tp1 = fk_dot3(t10, t11, t12, p01, p11, p21);
    tp2 = fk_dot3(t10, t11, t12, p02, p12, p22);
    FK_MARK_OVF(p_err, tp0); FK_MARK_OVF(p_err, tp1); FK_MARK_OVF(p_err, tp2);
    fix16_t np10 = fk_add(fk_dot3(tp0, tp1, tp2, t00, t01, t02), fk_dot1(k1, rkt0));
    fix16_t np11 = fk_add(fk_dot3(tp0, tp1, tp2, t10, t11, t12), fk_dot1(k1, rkt1));
    fix16_t np12 = fk_add(fk_dot3(tp0, tp1, tp2, t20, t21, t22), fk_dot1(k1, rkt2));
    FK_MARK_OVF(p_err, np10); FK_MARK_OVF(p_err, np11); FK_MARK_OVF(p_err, np12);
    P->data[1][0] = np10; P->data[1][1] = np11; P->data[1][2] = np12;

    tp0 = fk_dot3(t20, t21, t22, p00, p10, p20);
    tp1 = fk_dot3(t20, t21, t22, p01, p11, p21);
    tp2 = fk_dot3(t20, t21, t22, p02, p12, p22);
    FK_MARK_OVF(p_err, tp0); FK_MARK_OVF(p_err, tp1); FK_MARK_OVF(p_err, tp2);
    fix16_t np20 = fk_add(fk_dot3(tp0, tp1, tp2, t00, t01, t02), fk_dot1(k2, rkt0));
    fix16_t np21 = fk_add(fk_dot3(tp0, tp1, tp2, t10, t11, t12), fk_dot1(k2, rkt1));
    fix16_t np22 = fk_add(fk_dot3(tp0, tp1, tp2, t20, t21, t22), fk_dot1(k2, rkt2));
    FK_MARK_OVF(p_err, np20); FK_MARK_OVF(p_err, np21); FK_MARK_OVF(p_err, np22);
    P->data[2][0] = np20; P->data[2][1] = np21; P->data[2][2] = np22;
    P->errors = p_err;
#endif
}

#endif /* !FIXMATH_NO_64BIT */


#ifndef KALMAN_DISABLE_C

/*!
* \brief Initializes the Kalman Filter
* \param[in] kf The Kalman Filter structure to initialize
* \param[in] num_states The number of state variables
* \param[in] num_inputs The number of input variables
*/
void kalman_filter_initialize(kalman16_t *const kf, uint_fast8_t num_states, uint_fast8_t num_inputs)
{
    kf->A.rows = num_states;
    kf->A.columns = num_states;
    kf->A.errors = 0;
    mf16_fill(&kf->A, 0);
    
    kf->P.rows = num_states;
    kf->P.columns = num_states;
    kf->P.errors = 0;
    mf16_fill(&kf->P, 0);

    kf->B.rows = num_states;
    kf->B.columns = num_inputs;
    kf->B.errors = 0;
    mf16_fill(&kf->B, 0);

#ifndef KALMAN_TIME_VARYING

    kf->Q.rows = num_states;
    kf->Q.columns = num_states;
    kf->Q.errors = 0;
    mf16_fill(&kf->Q, 0);

#else

    kf->Q.rows = num_inputs;
    kf->Q.columns = num_inputs;
    kf->Q.errors = 0;
    mf16_fill(&kf->Q, 0);

#endif

    kf->x.rows = num_states;
    kf->x.columns = 1;
    kf->x.errors = 0;
    mf16_fill(&kf->x, 0);

    kf->u.rows = num_inputs;
    kf->u.columns = 1;
    kf->u.errors = 0;
    mf16_fill(&kf->u, 0);
}

#endif

#ifndef KALMAN_DISABLE_UC

/*!
* \brief Initializes the Kalman Filter
* \param[in] kf The Kalman Filter structure to initialize
* \param[in] num_states The number of state variables
*/
void kalman_filter_initialize_uc(kalman16_uc_t *const kf, uint_fast8_t num_states)
{
    kf->A.rows = num_states;
    kf->A.columns = num_states;
    kf->A.errors = 0;
    mf16_fill(&kf->A, 0);

    kf->P.rows = num_states;
    kf->P.columns = num_states;
    kf->P.errors = 0;
    mf16_fill(&kf->P, 0);

    kf->x.rows = num_states;
    kf->x.columns = 1;
    kf->x.errors = 0;
    mf16_fill(&kf->x, 0);

    kf->Q.rows = num_states;
    kf->Q.columns = num_states;
    kf->Q.errors = 0;
    mf16_fill(&kf->Q, 0);
}

#endif // KALMAN_DISABLE_UC

/*!
* \brief Sets the measurement vector
* \param[in] kfm The Kalman Filter measurement structure to initialize
* \param[in] num_states The number of states
* \param[in] num_measurements The number of observations
*/
void kalman_observation_initialize(kalman16_observation_t *const kfm, uint_fast8_t num_states, uint_fast8_t num_observations)
{
    kfm->H.rows = num_observations;
    kfm->H.columns = num_states;
    kfm->H.errors = 0;
    mf16_fill(&kfm->H, 0);

    kfm->R.rows = num_observations;
    kfm->R.columns = num_observations;
    kfm->R.errors = 0;
    mf16_fill(&kfm->R, 0);

    kfm->z.rows = num_observations;
    kfm->z.columns = 1;
    kfm->z.errors = 0;
    mf16_fill(&kfm->z, 0);
}

#ifndef KALMAN_DISABLE_C

/*!
* \brief Performs the time update / prediction step of only the state vector
* \param[in] kf The Kalman Filter structure to predict with.
*/
HOT NONNULL
void kalman_predict_x(register kalman16_t *const kf)
{
    // matrices and vectors
    const mf16 *RESTRICT const A = &kf->A;
    const mf16 *RESTRICT const B = &kf->B;
    const mf16 *RESTRICT const u = &kf->u;
    mf16 *RESTRICT const x = &kf->x;

    /************************************************************************/
    /* Predict next state using system dynamics                             */
    /* x = A*x                                                              */
    /************************************************************************/

    // x = A*x + B*u
#ifndef FIXMATH_NO_64BIT
    if (A->rows == 2 && A->columns == 2 && x->rows == 2 && x->columns == 1 &&
        (B->columns == 0 || (B->columns == 1 && B->rows == 2 && u->rows == 1 && u->columns == 1)))
    {
        const fix16_t x0 = x->data[0][0], x1 = x->data[1][0];
        fix16_t nx0 = fk_dot2(A->data[0][0], A->data[0][1], x0, x1);
        fix16_t nx1 = fk_dot2(A->data[1][0], A->data[1][1], x0, x1);
        uint8_t err;
        if (B->columns == 1)
        {
            const fix16_t u0 = u->data[0][0];
            err = B->errors | u->errors;
            nx0 = fk_add(nx0, fk_dot1(B->data[0][0], u0));
            nx1 = fk_add(nx1, fk_dot1(B->data[1][0], u0));
        }
        else
        {
            err = A->errors | x->errors;
        }
        FK_MARK_OVF(err, nx0);
        FK_MARK_OVF(err, nx1);
        x->data[0][0] = nx0;
        x->data[1][0] = nx1;
        x->errors = err;
        return;
    }
    if (A->rows == 3 && A->columns == 3 && x->rows == 3 && x->columns == 1 &&
        (B->columns == 0 || (B->columns == 1 && B->rows == 3 && u->rows == 1 && u->columns == 1)))
    {
        const fix16_t x0 = x->data[0][0], x1 = x->data[1][0], x2 = x->data[2][0];
        fix16_t nx0 = fk_dot3(A->data[0][0], A->data[0][1], A->data[0][2], x0, x1, x2);
        fix16_t nx1 = fk_dot3(A->data[1][0], A->data[1][1], A->data[1][2], x0, x1, x2);
        fix16_t nx2 = fk_dot3(A->data[2][0], A->data[2][1], A->data[2][2], x0, x1, x2);
        uint8_t err;
        if (B->columns == 1)
        {
            const fix16_t u0 = u->data[0][0];
            err = B->errors | u->errors;
            nx0 = fk_add(nx0, fk_dot1(B->data[0][0], u0));
            nx1 = fk_add(nx1, fk_dot1(B->data[1][0], u0));
            nx2 = fk_add(nx2, fk_dot1(B->data[2][0], u0));
        }
        else
        {
            err = A->errors | x->errors;
        }
        FK_MARK_OVF(err, nx0);
        FK_MARK_OVF(err, nx1);
        FK_MARK_OVF(err, nx2);
        x->data[0][0] = nx0;
        x->data[1][0] = nx1;
        x->data[2][0] = nx2;
        x->errors = err;
        return;
    }
#endif

    // x = A*x
    mf16_mul(x, A, x);
    
    // TODO: Implement more efficient matrix/row vector multiply

    if (B->columns > 0)
    {
        mf16_mul_add(x, B, u);       // x += B*u (skip when there are no control inputs)
    }
}

#endif

#ifndef KALMAN_DISABLE_UC

/*!
* \brief Performs the time update / prediction step of only the state vector
* \param[in] kf The Kalman Filter structure to predict with.
*/
HOT NONNULL
void kalman_predict_x_uc(register kalman16_uc_t *const kf)
{
    // matrices and vectors
    const mf16 *RESTRICT const A = &kf->A;
    mf16 *RESTRICT const x = &kf->x;
    
    /************************************************************************/
    /* Predict next state using system dynamics                             */
    /* x = A*x                                                              */
    /************************************************************************/

    // x = A*x
#ifndef FIXMATH_NO_64BIT
    if (A->rows == 3 && A->columns == 3 && x->rows == 3 && x->columns == 1)
    {
        const fix16_t x0 = x->data[0][0], x1 = x->data[1][0], x2 = x->data[2][0];
        uint8_t err = A->errors | x->errors;
        fix16_t nx0 = fk_dot3(A->data[0][0], A->data[0][1], A->data[0][2], x0, x1, x2);
        fix16_t nx1 = fk_dot3(A->data[1][0], A->data[1][1], A->data[1][2], x0, x1, x2);
        fix16_t nx2 = fk_dot3(A->data[2][0], A->data[2][1], A->data[2][2], x0, x1, x2);
        FK_MARK_OVF(err, nx0);
        FK_MARK_OVF(err, nx1);
        FK_MARK_OVF(err, nx2);
        x->data[0][0] = nx0;
        x->data[1][0] = nx1;
        x->data[2][0] = nx2;
        x->errors = err;
        return;
    }
    if (A->rows == 2 && A->columns == 2 && x->rows == 2 && x->columns == 1)
    {
        const fix16_t x0 = x->data[0][0], x1 = x->data[1][0];
        uint8_t err = A->errors | x->errors;
        fix16_t nx0 = fk_dot2(A->data[0][0], A->data[0][1], x0, x1);
        fix16_t nx1 = fk_dot2(A->data[1][0], A->data[1][1], x0, x1);
        FK_MARK_OVF(err, nx0);
        FK_MARK_OVF(err, nx1);
        x->data[0][0] = nx0;
        x->data[1][0] = nx1;
        x->errors = err;
        return;
    }
#endif

    mf16_mul(x, A, x);
}

/*!
* \brief Performs the time update / prediction step of only the state vector
* \param[in] kf The Kalman Filter structure to predict with.
*/
HOT NONNULL
void kalman_cpredict_x_uc(register kalman16_uc_t *const kf, register fix16_t deltaT)
{
    // matrices and vectors
    const mf16 *RESTRICT const A = &kf->A;
    mf16 *RESTRICT const x = &kf->x;

    /************************************************************************/
    /* Predict next state using system dynamics                             */
    /* x = A*x                                                              */
    /************************************************************************/

    // x = A*x
#if 0
    mf16 dx;
    mf16_mul(&dx, A, x);
    mf16_add_scaled(x, x, &dx, deltaT);
#else
    mf16_mul_add_scaled(x, A, x, deltaT);
#endif
}

#endif // KALMAN_DISABLE_UC

#ifndef KALMAN_DISABLE_C

/*!
* \brief Performs the time update / prediction step of only the state covariance matrix
* \param[in] kf The Kalman Filter structure to predict with.
*/
HOT NONNULL
void kalman_predict_P(register kalman16_t *const kf)
{
    // matrices and vectors
    const mf16 *RESTRICT const A = &kf->A;
    const mf16 *RESTRICT const B = &kf->B;
    mf16 *RESTRICT const P = &kf->P;
    mf16 *RESTRICT const Q = &kf->Q;

    /************************************************************************/
    /* Predict next covariance using system dynamics and input              */
    /* P = A*P*A' + B*Q*B' if KALMAN_TIME_VARYING is defined                */
    /* P = A*P*A' + Q if KALMAN_TIME_VARYING is not defined                 */
    /************************************************************************/

    // P = A*P*A'
#if !defined(FIXMATH_NO_64BIT) && !defined(KALMAN_TIME_VARYING)
    if (A->rows == 2 && A->columns == 2 && P->rows == 2 && P->columns == 2 &&
        (B->rows == 0 || (Q->rows == 2 && Q->columns == 2)))
    {
        fk_predict_P_2x2(P, A, (B->rows > 0) ? Q : NULL);
        return;
    }
    if (A->rows == 3 && A->columns == 3 && P->rows == 3 && P->columns == 3 &&
        (B->rows == 0 || (Q->rows == 3 && Q->columns == 3)))
    {
        fk_predict_P_3x3(P, A, (B->rows > 0) ? Q : NULL);
        return;
    }
#endif

    mf16_mul_abat(P, A, P);                     // P = A*P*A'

    // TODO: this should work without P_temp
    // TODO: extract the code block below

    // P = P + B*Q*B'
    if (B->rows > 0)
    {
#ifndef KALMAN_TIME_VARYING
        mf16_add(P, P, Q);                      // P += Q
#else
        mf16_mul_abat_add(P, B, Q);             // P += B*Q*B'
#endif
    }
}

#endif

#ifndef KALMAN_DISABLE_UC

/*!
* \brief Performs the time update / prediction step of only the state covariance matrix
* \param[in] kf The Kalman Filter structure to predict with.
*/
HOT NONNULL
void kalman_predict_P_uc(register kalman16_uc_t *const kf)
{
    // matrices and vectors
    const mf16 *RESTRICT const A = &kf->A;
    const mf16 *RESTRICT const Q = &kf->Q;
    mf16 *RESTRICT const P = &kf->P;

    /************************************************************************/
    /* Predict next covariance using system dynamics and input              */
    /* P = A*P*A' + Q                                                       */
    /************************************************************************/

    // P = A*P*A'
#ifndef FIXMATH_NO_64BIT
    if (A->rows == 3 && A->columns == 3 && P->rows == 3 && P->columns == 3 &&
        Q->rows == 3 && Q->columns == 3)
    {
        fk_predict_P_3x3(P, A, Q);
        return;
    }
    if (A->rows == 2 && A->columns == 2 && P->rows == 2 && P->columns == 2 &&
        Q->rows == 2 && Q->columns == 2)
    {
        fk_predict_P_2x2(P, A, Q);
        return;
    }
#endif

    mf16_mul_abat(P, A, P);                 // P = A*P*A'
    mf16_add(P, P, Q);                      // P += Q
}

/*!
* \brief Performs the time update / prediction step of only the state covariance matrix
* \param[in] kf The Kalman Filter structure to predict with.
* \param[in] deltaT The time differential (seconds)
*/
HOT NONNULL
void kalman_cpredict_P_uc(register kalman16_uc_t *const kf, register fix16_t deltaT)
{
    // matrices and vectors
    const mf16 *RESTRICT const A = &kf->A;
    const mf16 *RESTRICT const Q = &kf->Q;
    mf16 *RESTRICT const P = &kf->P;

    /************************************************************************/
    /* Predict next covariance using system dynamics and input              */
    /* P = (A*P*A' + Q) * deltaT                                            */
    /************************************************************************/

    // P = A*P*A'
    mf16 dP;
    mf16_mul_abat(&dP, A, P);                 // dP = A*P*A'
    mf16_add_and_scale(P, &dP, Q, deltaT);    // P = (dP + Q)*deltaT
}

#endif // KALMAN_DISABLE_UC

#ifndef KALMAN_DISABLE_C
#ifndef KALMAN_DISABLE_LAMBDA

/*!
* \brief Performs the time update / prediction step of only the state covariance matrix
* \param[in] kf The Kalman Filter structure to predict with.
*/
HOT NONNULL
void kalman_predict_P_tuned(register kalman16_t *const kf, fix16_t lambda)
{
    // matrices and vectors
    const mf16 *RESTRICT const A = &kf->A;
    const mf16 *RESTRICT const B = &kf->B;
    mf16 *RESTRICT const P = &kf->P;

    /************************************************************************/
    /* Calculate lambda                                                     */
    /************************************************************************/

    static fix16_t last_lambda = F16(1);
    static fix16_t inv_lambda_cached = F16(1);

    register fix16_t inv_lambda = inv_lambda_cached;
    if (lambda != last_lambda)
    {
        last_lambda = lambda;

        // inv_lambda = 1/lambda^2
        inv_lambda_cached = inv_lambda = fix16_div(F16(1), fix16_sq(lambda));
    }

    /************************************************************************/
    /* Predict next covariance using system dynamics and input              */
    /* P = A*P*A' * 1/lambda^2 + B*Q*B' if KALMAN_TIME_VARYING is defined   */
    /* P = A*P*A' * 1/lambda^2 + Q if KALMAN_TIME_VARYING is not defined    */
    /************************************************************************/

    // P = A*P*A'
    mf16_mul_abat(P, A, P);                     // temp = A*P*A'
    mf16_mul_s(P, P, inv_lambda);               // P *= 1/(lambda^2)

    // TODO: extract the code block below

    // P = P + B*Q*B'
    if (B->rows > 0)
    {
#ifndef KALMAN_TIME_VARYING
        mf16_add(P, P, &kf->Q);                 // P += Q
#else
        mf16_mul_abat_add(P, B, &kf->Q);        // temp = B*Q*B'
#endif
    }
}

#endif // KALMAN_DISABLE_LAMBDA
#endif

#ifndef KALMAN_DISABLE_UC
#ifndef KALMAN_DISABLE_LAMBDA

/*!
* \brief Performs the time update / prediction step of only the state covariance matrix
* \param[in] kf The Kalman Filter structure to predict with.
*/
HOT NONNULL
void kalman_predict_P_tuned_uc(register kalman16_uc_t *const kf, fix16_t lambda)
{
    // matrices and vectors
    const mf16 *RESTRICT const A = &kf->A;
    const mf16 *RESTRICT const Q = &kf->Q;
    mf16 *RESTRICT const P = &kf->P;

    /************************************************************************/
    /* Calculate lambda                                                     */
    /************************************************************************/

    static fix16_t last_lambda = F16(1);
    static fix16_t inv_lambda_cached = F16(1);

    register fix16_t inv_lambda = inv_lambda_cached;
    if (lambda != last_lambda)
    {
        last_lambda = lambda;

        // inv_lambda = 1/lambda^2
        inv_lambda_cached = inv_lambda = fix16_div(F16(1), fix16_sq(lambda));
    }

    /************************************************************************/
    /* Predict next covariance using system dynamics and input              */
    /* P = A*P*A' * 1/lambda^2 + Q                                          */
    /************************************************************************/

    // P = A*P*A'
    mf16_mul_abat_s(P, A, P, inv_lambda);   // temp = A*P*A' * 1/(lambda^2)
    mf16_add(P, P, Q);                      // P += Q
}

#endif // KALMAN_DISABLE_LAMBDA
#endif // KALMAN_DISABLE_UC

#if !defined(KALMAN_DISABLE_C) || !defined(KALMAN_DISABLE_UC)

/*!
* \brief Performs the measurement update step.
* \param[in] kf The Kalman Filter structure to correct.
*/
HOT NONNULL
void kalman_correct(kalman16_t *kf, kalman16_observation_t *kfm)
{
    mf16 *RESTRICT const        x = &kf->x;
    mf16 *RESTRICT const        P = &kf->P;
    const mf16 *RESTRICT const  H = &kfm->H;

#ifndef FIXMATH_NO_64BIT
    if (H->rows == 1 && kfm->z.rows == 1 && kfm->z.columns == 1 &&
        kfm->R.rows == 1 && kfm->R.columns == 1 &&
        (x->errors | P->errors | H->errors | kfm->R.errors | kfm->z.errors) == 0)
    {
        if (H->columns == 3 && x->rows == 3 && x->columns == 1 &&
            P->rows == 3 && P->columns == 3)
        {
            fk_correct_3x1(x, P, H, &kfm->R, &kfm->z);
            return;
        }
        if (H->columns == 2 && x->rows == 2 && x->columns == 1 &&
            P->rows == 2 && P->columns == 2)
        {
            fk_correct_2x1(x, P, H, &kfm->R, &kfm->z);
            return;
        }
    }
#endif

    static mf16 K, S, y,
        temp_HP,    // { H->rows, H->columns };
        temp_PHt;   // { P->rows, H->columns };

    /************************************************************************/
    /* Calculate innovation and residual covariance                         */
    /* y = z - H*x                                                          */
    /* S = H*P*H' + R                                                       */
    /************************************************************************/

    // y = z - H*x
    mf16_mul(&y, H, x);
    mf16_sub(&y, &kfm->z, &y);

    // S = H*P*H' + R
    mf16_mul_abat(&S, H, P);               // temp = H*P*H'
    mf16_add(&S, &kfm->R, &S);                // S += R 

    /************************************************************************/
    /* Calculate Kalman gain                                                */
    /* K = P*H' * S^-1                                                      */
    /************************************************************************/

    // K = P*H' * S^-1
    mf16_cholesky(&S, &S);
    mf16_invert_lt(&S, &S);               // Sinv = S^-1
    mf16_mul_bt(&temp_PHt, P, H);         // temp = P*H'
    mf16_mul(&K, &temp_PHt, &S);          // K = temp*Sinv

    /************************************************************************/
    /* Correct state prediction                                             */
    /* x = x + K*y                                                          */
    /************************************************************************/

    // x = x + K*y 
    mf16_mul_add(x, &K, &y);

#ifndef KALMAN_JOSEPH_FORM

    /************************************************************************/
    /* Correct state covariances                                            */
    /* P = (I-K*H) * P                                                      */
    /*   = P - K*(H*P)                                                      */
    /************************************************************************/

    // P = P - K*(H*P)
    mf16_mul(&temp_HP, H, P);                   // temp_HP = H*P
    mf16_mul_sub(P, &K, &temp_HP);              // P -= K*temp_HP

#else

    /************************************************************************/
    /* Correct state covariances                                            */
	/* Joseph form                                                          */
    /* P = (I-K*H)*P*(I-K*H)' + K*R*K'                                      */
    /************************************************************************/

    /* Compute temp_HP = I - K*H in a single pass (avoids double zeroing). */
    {
        const int n = H->columns;
        const int m = K.columns;
        int r, c;
        temp_HP.rows = (uint8_t)n;
        temp_HP.columns = (uint8_t)n;
        temp_HP.errors = K.errors | H->errors;
        if (K.columns != H->rows)
            temp_HP.errors |= FIXMATRIX_DIMERR;
        for (r = 0; r < n; ++r)
        {
            const fix16_t *krow = &K.data[r][0];
            fix16_t *trow = &temp_HP.data[r][0];
            for (c = 0; c < n; ++c)
            {
                fix16_t kh = fk_dot(krow, 1, &H->data[0][c], FIXMATRIX_MAX_SIZE, (uint_fast8_t)m);
                fix16_t diag = (r == c) ? fix16_one : 0;
                fix16_t val = fk_sub(diag, kh);
#ifndef FIXMATH_NO_OVERFLOW
                if (val == fix16_overflow)
                    temp_HP.errors |= FIXMATRIX_OVERFLOW;
#endif
                trow[c] = val;
            }
        }
    }
    mf16_mul_abat(P, &temp_HP, P);              // P = (I-K*H)*P*(I-K*H)'
    mf16_mul_abat_add(P, &K, &kfm->R);          // P += K*R*K'

#endif /* KALMAN_JOSEPH_FORM */

}

#endif

