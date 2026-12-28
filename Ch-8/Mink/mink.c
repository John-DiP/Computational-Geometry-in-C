/*
This code is described in "Computational Geometry in C" (Second Edition),
Chapter 8.  It is not written to be comprehensible without the
explanation in that book.

Compile: gcc -o mink mink.c (or simply: make)

Written by Joseph O'Rourke.
Last modified: December 1997
Questions to orourke@cs.smith.edu.
--------------------------------------------------------------------
This code is Copyright 1997 by Joseph O'Rourke.  It may be freely
redistributed in its entirety provided that this copyright notice is
not removed.
--------------------------------------------------------------------
*/

#define _CRT_SECURE_NO_WARNINGS
#include <stdio.h>
#include <stdlib.h>

#define X 0
#define Y 1
typedef enum { FALSE, TRUE }   bool;

#define DIM 2               /* Dimension of points */
typedef int tPointi[DIM];   /* Type integer point */

/*----------Point(s) Structure-------------*/
typedef struct tPointStructure tsPoint;
typedef tsPoint* tPoint;
struct tPointStructure {
    int     vnum;
    tPointi v;
    bool    primary;
};

/* Global variables */
#define PMAX 1000					/* Max # of points */
typedef tsPoint tPointArray[PMAX];
static tPointArray P;

int m;  /* Total number of points in both polygons */
int n;  /* Number of points in primary polygon */
int s;  /* Number of points in secondary polygon */

/*----------Function Prototypes-------------*/
int     AreaSign(tPointi a, tPointi b, tPointi c);
int     ReadPoints(tPointi p0);
void    PrintPoints(void);
void    SubVec(tPointi a, tPointi b, tPointi c);
void    AddVec(tPointi a, tPointi b, tPointi c);
void    Vectorize(void);
int     Compare(const void* tp1, const void* tp2);
void    OutputPolygons(void);
void    Convolve(int j0, tPointi p0);
/*------------------------------------------*/

int main() {
    tPointi p0 = { 0,0 };
    int j0;               /* index of start point */

    j0 = ReadPoints(p0);
    PrintPoints();
    OutputPolygons();
    Vectorize();
    PrintPoints();
    qsort(
        &P[0],             /* pointer to 1st elem */
        m,                 /* number of elems */
        sizeof(tsPoint), /* size of each elem */
        Compare            /* -1,0,+1 compare function */
    );
    fprintf(stderr, "%%After qsort of vectors:");
    PrintPoints();
    Convolve(j0, p0);
    return 0;
}

int AreaSign(tPointi a, tPointi b, tPointi c) {
    double area2;

    area2 = (b[0] - a[0]) * (double)(c[1] - a[1]) -
        (c[0] - a[0]) * (double)(b[1] - a[1]);

    /* The area should be an integer. */
    if (area2 > 0.5) return  1;
    else if (area2 < -0.5) return -1;
    else                     return  0;
}

/*---------------------------------------------------------------------
Reads in the coordinates of the points from stdin, filling in P,
and setting the three global counters m=n+s.
Returns a start point p0.
---------------------------------------------------------------------*/
int ReadPoints(tPointi p0) {
    int i;
    int xmin, ymin, xmax, ymax;     /* Primary min & max */
    int sxmin, symin, sxmax, symax; /* Secondary min & max */
    int mp, ms; /* i index of max (u-r) primary and secondary points */

    m = 0;
    if (scanf("%d", &n) != 1 || n < 3 || n > PMAX - 3)
        fprintf(stderr, "Primary vertex count must be 3 to %d\n", PMAX - 3), exit(EXIT_FAILURE);
    for (i = 0; i < n; i++) {
        if (scanf("%d %d", &P[i].v[X], &P[i].v[Y]) != 2)
            fprintf(stderr, "Bad or missing primary vertex %d\n", i), exit(EXIT_FAILURE);
        P[i].vnum = i;
        P[i].primary = TRUE;
        m++;
    }

    if (scanf("%d", &s) != 1 || s < 3 || s > PMAX - n)
        fprintf(stderr, "Secondary vertex count must be 3 to %d\n", PMAX - n), exit(EXIT_FAILURE);
    for (i = 0; i < s; i++) {
        if (scanf("%d %d", &P[n + i].v[X], &P[n + i].v[Y]) != 2)
            fprintf(stderr, "Bad or missing secondary vertex %d\n", i), exit(EXIT_FAILURE);
        /* Reflect secondary polygon */
        P[n + i].v[X] = -P[n + i].v[X];
        P[n + i].v[Y] = -P[n + i].v[Y];
        P[n + i].vnum = i;
        P[n + i].primary = FALSE;
        m++;
    }
    /* The secondary polygon must be convex and counterclockwise. */
    for (i = 0; i < s; i++)
        if (AreaSign(P[n + i].v, P[n + (i + 1) % s].v, P[n + (i + 2) % s].v) < 0)
            fprintf(stderr, "Secondary polygon must be convex and counterclockwise\n"), exit(EXIT_FAILURE);

    /* Compute Bounding Box and output SVG header. */
    xmin = xmax = P[0].v[X];
    ymin = ymax = P[0].v[Y];
    mp = 0;
    for (i = 1; i < n; i++) {
        if (P[i].v[X] > xmax) xmax = P[i].v[X];
        else if (P[i].v[X] < xmin) xmin = P[i].v[X];
        if (P[i].v[Y] > ymax) { ymax = P[i].v[Y]; mp = i; }
        else if (P[i].v[Y] == ymax && (P[i].v[X] > P[mp].v[X])) mp = i;
        else if (P[i].v[Y] < ymin) ymin = P[i].v[Y];
    }
    fprintf(stderr, "%%Index of upper rightmost primary, i=mp = %d\n", mp);
    fprintf(stderr, "%%highest primary: %d %d\n", P[mp].v[X], P[mp].v[Y]);

    sxmin = sxmax = P[n].v[X];
    symin = symax = P[n].v[Y];
    ms = n;
    /* ms update lines corrected by Rishikesh.Parthasarathi@inrialpes.fr */
    for (i = 1; i < s; i++) {
        if (P[n + i].v[X] > sxmax) sxmax = P[n + i].v[X];
        else if (P[n + i].v[X] < sxmin) sxmin = P[n + i].v[X];
        if (P[n + i].v[Y] > symax) { symax = P[n + i].v[Y]; ms = n + i; }
        else if (P[n + i].v[Y] == symax && (P[n + i].v[X] > P[ms].v[X])) ms = n + i;
        else if (P[n + i].v[Y] < symin) symin = P[n + i].v[Y];
    }
    fprintf(stderr, "%%Index of upper rightmost secondary, i=ms = %d\n", ms);
    fprintf(stderr, "%%highest secondary: %d %d\n", P[ms].v[X], P[ms].v[Y]);

    /* Compute the start point: upper rightmost of both. */
    fprintf(stderr, "%%p0=(%d,%d)\n", p0[X], p0[Y]);
    AddVec(p0, P[mp].v, p0);
    fprintf(stderr, "%%p0=(%d,%d)\n", p0[X], p0[Y]);
    AddVec(p0, P[ms].v, p0);
    fprintf(stderr, "%%p0=(%d,%d)\n", p0[X], p0[Y]);

    /* SVG header: the box covers both polygons and their sum. */
    {
        int lox = xmin + sxmin, loy = ymin + symin;
        int hix = xmax + sxmax, hiy = ymax + symax;
        if (xmin < lox) lox = xmin;
        if (sxmin < lox) lox = sxmin;
        if (ymin < loy) loy = ymin;
        if (symin < loy) loy = symin;
        if (xmax > hix) hix = xmax;
        if (sxmax > hix) hix = sxmax;
        if (ymax > hiy) hiy = ymax;
        if (symax > hiy) hiy = symax;
        printf("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"500\" height=\"500\" viewBox=\"%d %d %d %d\">\n",
            lox - 1, -hiy - 1, hix - lox + 2, hiy - loy + 2);
        printf("<g transform=\"scale(1,-1)\" stroke=\"black\">\n");
    }

    fprintf(stderr, "%%j0 = %d\n", mp);
    return mp; /* j0: starting index. */
}

void PrintPoints(void) {
    int i;

    fprintf(stderr, "%%Points:\n");
    for (i = 0; i < m; i++)
        fprintf(stderr, "%%i=%d: primary=%d | vnum=%3d, x=%4d, y=%4d\n",
            i, P[i].primary, P[i].vnum, P[i].v[X], P[i].v[Y]);
}

void OutputPolygons(void) {
    int i;

    /* Primary polygon, filled gray. */
    printf("<polygon fill=\"#ccc\" vector-effect=\"non-scaling-stroke\" points=\"");
    for (i = 0; i < n; i++)
        printf("%d,%d ", P[i].v[X], P[i].v[Y]);
    printf("\"/>\n");

    /* Secondary polygon (reflected). */
    printf("<polygon fill=\"none\" vector-effect=\"non-scaling-stroke\" points=\"");
    for (i = 0; i < s; i++)
        printf("%d,%d ", P[n + i].v[X], P[n + i].v[Y]);
    printf("\"/>\n");
}

/*---------------------------------------------------------------------
a - b ==> c.
---------------------------------------------------------------------*/
void SubVec(tPointi a, tPointi b, tPointi c) {
    int i;

    /*printf("a=(%d,%d); b=(%d,%d)\n",a[X],a[Y],b[X],b[Y]);*/
    for (i = 0; i < DIM; i++)
        c[i] = a[i] - b[i];
}

/*---------------------------------------------------------------------
a + b ==> c.
---------------------------------------------------------------------*/
void AddVec(tPointi a, tPointi b, tPointi c) {
    int i;

    /*printf("a=(%d,%d); b=(%d,%d)\n",a[X],a[Y],b[X],b[Y]);*/
    for (i = 0; i < DIM; i++)
        c[i] = a[i] + b[i];
}

void Vectorize(void) {
    int i;
    tPointi last;  /* Holds the last vector difference. */

    fprintf(stderr, "%%Vectorize\n");
    SubVec(P[0].v, P[n - 1].v, last);
    for (i = 0; i < n - 1; i++) {
        /*printf("i/i+1=%d,%d\n", i, i+1 );*/
        SubVec(P[i + 1].v, P[i].v, P[i].v);
    }
    P[n - 1].v[X] = last[X];
    P[n - 1].v[Y] = last[Y];

    SubVec(P[n].v, P[n + s - 1].v, last);
    for (i = 0; i < s - 1; i++) {
        /*printf("i/i+1=%d,%d\n", n+i, n+i+1 );*/
        SubVec(P[n + i + 1].v, P[n + i].v, P[n + i].v);
    }
    P[n + s - 1].v[X] = last[X];
    P[n + s - 1].v[Y] = last[Y];
}

int Compare(const void* tpi, const void* tpj) {
    int a;             /* AreaSign result */
    int x, y;          /* projections in 1st quadrant */
    tPoint pi, pj;     /* Recasted points */
    tPointi Origin = { 0,0 };
    pi = (tPoint)tpi;
    pj = (tPoint)tpj;

    /* A vector in the open   upper halfplane is after
       a vector in the closed lower halfplane. */
    if ((pi->v[Y] > 0) && (pj->v[Y] <= 0))
        return  1;
    else if ((pi->v[Y] <= 0) && (pj->v[Y] > 0))
        return -1;

    /* A vector on the x-axis and one in the lower halfplane
       are handled by the Left computation below. */

       /* Both vectors on the x-axis requires special handling. */
    else if ((pi->v[Y] == 0) && (pj->v[Y] == 0)) {
        if ((pi->v[X] < 0) && (pj->v[X] > 0))
            return -1;
        if ((pi->v[X] > 0) && (pj->v[X] < 0))
            return  1;
        else if (abs(pi->v[X]) < abs(pj->v[X]))
            return  -1;
        else if (abs(pi->v[X]) > abs(pj->v[X]))
            return   1;
        else
            return  0;
    }

    /* Otherwise, both in open upper halfplane,
       or both in closed lower halfplane, but not both on x-axis. */
    else {

        a = AreaSign(Origin, pi->v, pj->v);
        if (a > 0)
            return -1;
        else if (a < 0)
            return 1;
        else { /* Begin collinear */
            x = abs(pi->v[X]) - abs(pj->v[X]);
            y = abs(pi->v[Y]) - abs(pj->v[Y]);

            if ((x < 0) || (y < 0))
                return -1;
            else if ((x > 0) || (y > 0))
                return 1;
            else /* points are coincident */
                return 0;
        } /* End collinear */
    }
}

void Convolve(int j0, tPointi p) {
    int i = 0;  /* Index into sorted edge vectors P */
    int j;  /* Primary polygon indices */

    fprintf(stderr, "%%Convolve: Start array i = %d, primary j0= %d\n", i, j0);
    printf("<path fill=\"none\" stroke=\"red\" stroke-width=\"2\" vector-effect=\"non-scaling-stroke\" d=\"\n");
    printf("M %d %d\n", p[X], p[Y]);

    i = 0;  /* Start at angle -pi, rightward vector. */
    j = j0; /* Start searching for j0. */
    do {

        /* Advance around secondary edges until next j reached. */
        while (!(P[i].primary && P[i].vnum == j)) {
            if (!P[i].primary) {
                AddVec(p, P[i].v, p);
                printf("L %d %d\n", p[X], p[Y]);
            }
            i = (i + 1) % m;
            fprintf(stderr, "%%X: i incremented to %d\n", i);
        }

        /* Advance one primary edge. */
        fprintf(stderr, "%%X: j=%d found at i=%d\n", j, i);
        AddVec(p, P[i].v, p);
        printf("L %d %d\n", p[X], p[Y]);
        j = (j + 1) % n;
        fprintf(stderr, "%%X: j incremented to %d\n", j);

    } while (j != j0);

    /* Finally, complete circuit on secondary/robot polygon. */
    while (i != 0) {
        if (!P[i].primary) {
            AddVec(p, P[i].v, p);
            printf("L %d %d\n", p[X], p[Y]);
        }
        i = (i + 1) % m;
        fprintf(stderr, "%%X: i incremented to %d in final circuit\n", i);
    }

    printf("Z\"/>\n</g>\n</svg>\n");
}