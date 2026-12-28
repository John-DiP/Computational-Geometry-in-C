/*
This code is described in "Computational Geometry in C" (Second Edition),
Chapter 8.  It is not written to be comprehensible without the
explanation in that book.

Prints out one arm configuration to reach given target.
Assumes number of links >= 3.
Input:
   nlinks           Number of links
   L1 L2 ... Ln     Link lengths
   x0 y0            target0
   x1 x2            target1
   ...

Written by Joseph O'Rourke.
Last modified: December 1997
Questions to orourke@cs.smith.edu.
--------------------------------------------------------------------
This code is Copyright 1998 by Joseph O'Rourke.  It may be freely
redistributed in its entirety provided that this copyright notice is
not removed.
--------------------------------------------------------------------
*/

#define _CRT_SECURE_NO_WARNINGS
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define	X 0
#define	Y 1
#define	NLINKS	20
typedef	enum { FALSE, TRUE }	bool;

#define DIM     2               /* Dimension of points */
typedef int     tPointi[DIM];   /* type integer point */
typedef double  tPointd[DIM];   /* type double point */

/*----------Function Prototypes-------------*/
void	ReadTarget(tPointi target);
int	ReadLinks(void);
void	PrintLinks(void);
void	LineTo_i(tPointi p);
void	MoveTo_i(tPointi p);
void	LineTo_d(tPointd p);
bool	Solve3(int L1, int L2, int L3, tPointi target);
int	TwoCircles(tPointi c1, int r1, tPointi c2, int r2, tPointd p);
int	TwoCircles0a(int r1, tPointi c2, int r2, tPointd p);
int	TwoCircles0b(int r1, tPointi c2, int r2, tPointd p);
void	TwoCircles00(int r1, double a2, int r2, tPointd p);
void	SubVec(tPointi a, tPointi b, tPointi c);
bool	EqPointi(tPointi a, tPointi b);
double	Length2(tPointi v);
bool	Solve2(int L1, int L2, tPointi target, tPointd J);
bool	Nested(int L1, int L2, int L3, tPointi target);
bool	Solven(int nlinks);
void	SVGOpen(void);
void	SVGClose(void);
/*------------------------------------------*/

/* Global variables. */
int	linklen[NLINKS];	/* link lengths */
int	nlinks;			/* number of links */
tPointi	target;			/* target point */
double	dotradius;		/* size of target marker */

int main() {
    tPointi origin = { 0,0 };

    nlinks = ReadLinks();
    SVGOpen();
    while (TRUE) { /* loop broken by EOF in ReadTarget */
        ReadTarget(target);
        MoveTo_i(origin);
        if (!Solven(nlinks))
            fprintf(stderr, "Solven: no solutions for (%d,%d)\n", target[X], target[Y]);
        else
            LineTo_i(target);
        printf("\"/>\n");
        /* Mark the target. */
        printf("<circle fill=\"red\" cx=\"%d\" cy=\"%d\" r=\"%g\"/>\n",
            target[X], target[Y], dotradius);
    }
}

bool Solven(int nlinks) {
    int i;
    int m;              /* index of median link */
    int L1, L2, L3;     /* length of links between kinks */
    int totlength;      /* total length of all links */
    int halflength;     /* floor of half of total */

    /* Compute total & half length. */
    totlength = 0;
    for (i = 0; i < nlinks; i++)
        totlength += linklen[i];
    halflength = totlength / 2;

    /* Find median link. */
    L1 = 0;
    for (m = 0; m < nlinks; m++) {
        if ((L1 + linklen[m]) > halflength)
            break;
        L1 += linklen[m];
    }

    L2 = linklen[m];
    L3 = totlength - L1 - L2;
    if (Solve3(L1, L2, L3, target))
        return  TRUE;
    else return  FALSE;
}

bool Solve3(int L1, int L2, int L3, tPointi target) {
    tPointd Jk = { 0.0, 0.0 };      /* coords of kinked joint returned by Solve2 */
    tPointi J1;      /* Joint1 on x-axis */
    tPointi Ttarget; /* translated target */

    fprintf(stderr, "%%==>Solve3: links = %d,%d,%d\n", L1, L2, L3);
    if (Solve2(L1 + L2, L3, target, Jk)) {
        fprintf(stderr, "%%Solve3: link1=%d, link2=%d, joint=\n", L1 + L2, L3);
        LineTo_d(Jk);
        return TRUE;
    }
    else if (Solve2(L1, L2 + L3, target, Jk)) {
        fprintf(stderr, "%%Solve3: link1=%d, link2=%d, joint=\n", L1, L2 + L3);
        LineTo_d(Jk);
        return TRUE;
    }
    else {   /* pin J0 to 0. */
        /* Shift so J1 is origin. */
        J1[X] = L1;   J1[Y] = 0;
        SubVec(target, J1, Ttarget);
        if (Solve2(L2, L3, Ttarget, Jk)) {
            /* Shift solution back to origin. */
            Jk[X] += L1;
            fprintf(stderr, "%%Solve3: link1=%d, link2=%d, link3=%d, joints=\n", L1, L2, L3);
            LineTo_i(J1);
            LineTo_d(Jk);
            return TRUE;
        }
        else {
            /* Not in the original: some targets near the origin need the
               first link to point away from the target, not along x. */
            double d = sqrt(Length2(target));
            double ux = d > 0 ? target[X] / d : 1.0;
            double uy = d > 0 ? target[Y] / d : 0.0;
            double r = d + L1;      /* distance from joint 1 to target */
            double x, y;
            tPointd P1;

            if (r > L2 + L3 || r < abs(L2 - L3))
                return FALSE;
            P1[X] = -L1 * ux;   P1[Y] = -L1 * uy;
            x = ((double)L2 * L2 - (double)L3 * L3 + r * r) / (2 * r);
            y = (double)L2 * L2 - x * x;
            y = y > 0 ? sqrt(y) : 0;
            Jk[X] = P1[X] + x * ux - y * uy;
            Jk[Y] = P1[Y] + x * uy + y * ux;
            LineTo_d(P1);
            LineTo_d(Jk);
            return TRUE;
        }
    }
}

bool Solve2(int L1, int L2, tPointi target, tPointd J) {
    tPointi c1 = { 0,0 };  /* center of circle 1 */
    int nsoln;           /* # of solns: 0,1,2,3(infinite) */

    nsoln = TwoCircles(c1, L1, target, L2, J);
    fprintf(stderr, "%%<==Solve2: L1=%d, L2=%d; nsoln=%d, target=(%d,%d),J=(%g,%g)\n",
        L1, L2, nsoln, target[X], target[Y], J[X], J[Y]);
    return nsoln != 0;
}

/*---------------------------------------------------------------------
TwoCircles finds an intersection point between two circles.
General routine: no assumptions. Returns # of intersections; point in p.
---------------------------------------------------------------------*/
int TwoCircles(tPointi c1, int r1, tPointi c2, int r2, tPointd p) {
    tPointi c;
    tPointd q = { 0.0, 0.0 };
    int nsoln = -1;

    /* Translate so that c1={0,0}. */
    SubVec(c2, c1, c);
    nsoln = TwoCircles0a(r1, c, r2, q);
    /* Translate back. */
    p[X] = q[X] + c1[X];
    p[Y] = q[Y] + c1[Y];
    return nsoln;
}

/*---------------------------------------------------------------------
TwoCircles0a assumes that the first circle is centered on the origin.
Returns # of intersections: 0, 1, 2, 3 (inf); point in p.
---------------------------------------------------------------------*/
int TwoCircles0a(int r1, tPointi c2, int r2, tPointd p) {
    double dc2;              /* dist to center 2 squared */
    double rplus2, rminus2;  /* (r1 +/- r2)^2 */
    double f;                /* fraction along c2 for nsoln=1 */

    /* Handle special cases. */
    dc2 = Length2(c2);
    rplus2 = (r1 + r2) * (r1 + r2);
    rminus2 = (r1 - r2) * (r1 - r2);

    /* No solution if c2 out of reach + or -. */
    if ((dc2 > rplus2) || (dc2 < rminus2))
        return   0;

    /* One solution if c2 just reached. */
    /* Then solution is r1-of-the-way (f) to c2. */
    if (dc2 == rplus2) {
        f = r1 / (double)(r1 + r2);
        p[X] = f * c2[X];   p[Y] = f * c2[Y];
        return 1;
    }
    if (dc2 == rminus2) {
        if (rminus2 == 0) {   /* Circles coincide. */
            p[X] = r1;    p[Y] = 0;
            return 3;
        }
        f = r1 / (double)(r1 - r2);
        p[X] = f * c2[X];   p[Y] = f * c2[Y];
        return 1;
    }

    /* Two intersections. */
    return TwoCircles0b(r1, c2, r2, p);
}

/*---------------------------------------------------------------------
TwoCircles0b also assumes that the 1st circle is origin-centered.
---------------------------------------------------------------------*/
int TwoCircles0b(int r1, tPointi c2, int r2, tPointd p) {
    double a2;          /* center of 2nd circle when rotated to x-axis */
    tPointd q;          /* one solution when c2 on x-axis */
    double cost, sint;  /* sine and cosine of angle of c2 */

    /* Rotate c2 to a2 on x-axis. */
    a2 = sqrt(Length2(c2));
    cost = c2[X] / a2;
    sint = c2[Y] / a2;

    TwoCircles00(r1, a2, r2, q);

    /* Rotate back */
    p[X] = cost * q[X] + -sint * q[Y];
    p[Y] = sint * q[X] + cost * q[Y];

    return 2;
}

/*---------------------------------------------------------------------
TwoCircles00 assumes circle centers are (0,0) and (a2,0).
---------------------------------------------------------------------*/
void TwoCircles00(int r1, double a2, int r2, tPointd p) {
    double r1sq, r2sq;
    r1sq = r1 * r1;
    r2sq = r2 * r2;

    /* Return only positive-y soln in p. */
    p[X] = (a2 + (r1sq - r2sq) / a2) / 2;
    p[Y] = sqrt(r1sq - p[X] * p[X]);
    fprintf(stderr, "%%TwoCircles00: p=(%g,%g)\n", p[X], p[Y]);
}

void ReadTarget(tPointi target) {
    int i, readerror;

    for (i = 0; i < DIM; i++) {
        readerror = scanf("%d", &target[i]);
        if (readerror != 1) {
            SVGClose();
            exit(EXIT_SUCCESS);
        }
    }
    fprintf(stderr, "%%Target point = (%d,%d)\n", target[X], target[Y]);
}

void LineTo_i(tPointi p) {
    printf("%d,%d ", p[X], p[Y]);
}

void MoveTo_i(tPointi p) {
    printf("<polyline fill=\"none\" stroke=\"black\" vector-effect=\"non-scaling-stroke\" points=\"%d,%d ", p[X], p[Y]);
}

void LineTo_d(tPointd p) {
    printf("%.2f,%.2f ", p[X], p[Y]);
}

int ReadLinks(void) {
    int i, length;

    if (scanf("%d", &nlinks) != 1 || nlinks < 3 || nlinks > NLINKS)
        fprintf(stderr, "Number of links must be 3 to %d\n", NLINKS), exit(EXIT_FAILURE);
    for (i = 0; i < nlinks; i++) {
        if (scanf("%d", &length) != 1 || length <= 0)
            fprintf(stderr, "Link lengths must be positive integers\n"), exit(EXIT_FAILURE);
        linklen[i] = length;
    }
    return nlinks;
}

void PrintLinks() {
    int   i;

    fprintf(stderr, "%%");
    for (i = 0; i < nlinks; i++)
        printf("%d:%d\t", i, linklen[i]);
    putchar('\n');
}

bool EqPointi(tPointi a, tPointi b) {
    int i;

    for (i = 0; i < DIM; i++)
        if (a[i] != b[i])
            return FALSE;
    return TRUE;
}

double Length2(tPointi v) {
    int i;
    double ss;

    ss = 0;
    for (i = 0; i < DIM; i++)
        ss += v[i] * (double)v[i];
    return ss;
}

void SubVec(tPointi a, tPointi b, tPointi c) {
    int i;

    for (i = 0; i < DIM; i++) {
        c[i] = a[i] - b[i];
    }
}

void SVGOpen(void) {
    int i, totlength = 0, size;

    for (i = 0; i < nlinks; i++)
        totlength += linklen[i];
    size = totlength + totlength / 10 + 1;   /* reach plus a margin */
    dotradius = size / 80.0;

    printf("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"500\" height=\"500\" viewBox=\"%d %d %d %d\">\n",
        -size, -size, 2 * size, 2 * size);
    /* SVG's y axis points down, so flip it. */
    printf("<g transform=\"scale(1,-1)\">\n");
}

void SVGClose(void) {
    printf("</g>\n</svg>\n");
}