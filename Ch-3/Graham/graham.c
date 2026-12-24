/*
This code is described in "Computational Geometry in C" (Second Edition),
Chapter 3.  It is not written to be comprehensible without the
explanation in that book.

Input: 2n integer coordinates of points in the plane.
Output: the convex hull, as SVG on stdout; the trace goes to stderr.

NB: The original array storing the points is overwritten.

Compile: cl /W4 graham.c

Written by Joseph O'Rourke.
Last modified: October 1997
Questions to orourke@cs.smith.edu.

Modified from the original: builds with MSVC, writes SVG instead of
PostScript.
--------------------------------------------------------------------
This code is Copyright 1998 by Joseph O'Rourke.  It may be freely
redistributed in its entirety provided that this copyright notice is
not removed.
--------------------------------------------------------------------
*/

#define _CRT_SECURE_NO_WARNINGS
#include <stdio.h>
#include <stdlib.h>
#include "macros.h"

#define X   0
#define Y   1
typedef enum { FALSE, TRUE } bool;

#define DIM 2				/* Dimension of points */
typedef int tPointi[DIM];	/* Type integer point */

/*----------Point(s) Structure-------------*/
typedef struct tPointStructure tsPoint;
typedef tsPoint* tPoint;
struct tPointStructure {
	int     vnum;
	tPointi v;
	bool    delete;
};

/* Global variables */
#define PMAX    1000				/* Max # of points */
typedef tsPoint tPointArray[PMAX];
static tPointArray P;
int n = 0;							/* Actual # of points */
int ndelete = 0;					/* Number deleted */

/*----------Stack Structure-------------*/
typedef struct tStackCell tsStack; /* Used on in NEW() */
typedef tsStack* tStack;
struct tStackCell {
	tPoint   p;
	tStack   next;
};

/*----------Function Prototypes-------------*/
tStack	Pop(tStack s);
void    PrintStack(tStack t);
tStack  Push(tPoint p, tStack top);
tStack  Graham(void);
void    Squash(void);
void	Copy(int i, int j);
void    PrintSVG(tStack t);
int     Compare(const void* tp1, const void* tp2);
void    FindLowest(void);
void	Swap(int i, int j);

int     AreaSign(tPointi a, tPointi b, tPointi c);
bool    Left(tPointi a, tPointi b, tPointi c);
int     ReadPoints(void);
void    PrintPoints(void);

int main(void) {
	tStack top;

	n = ReadPoints();
	if (n < 3) {
		fprintf(stderr, "Need at least 3 points, got %d\n", n);
		return EXIT_FAILURE;
	}
	FindLowest();
	PrintPoints();
	qsort(
		&P[1],             /* pointer to 1st elem */
		n - 1,               /* number of elems */
		sizeof(tsPoint), /* size of each elem */
		Compare            /* -1,0,+1 compare function */
	);
	fprintf(stderr, "After sorting, ndelete = %d:\n", ndelete);
	PrintPoints();
	/* Draw all input points before any are squashed. */
	PrintSVG(NULL);
	if (ndelete > 0) {
		Squash();
		fprintf(stderr, "After squashing:\n");
	}
	if (n < 2) {
		fprintf(stderr, "All points coincide\n");
		printf("</g>\n</svg>\n");
		return EXIT_FAILURE;
	}

	top = Graham();
	fprintf(stderr, "Hull:\n");
	PrintStack(top);
	PrintSVG(top);
	return 0;
}

/*---------------------------------------------------------------------
FindLowest finds the rightmost lowest point and swaps with 0-th.
The lowest point has the min y-coord, and amongst those, the
max x-coord: so it is rightmost among the lowest.
---------------------------------------------------------------------*/
void FindLowest(void) {
	int i;
	int m = 0;	/* Index of lowest so far. */

	for (i = 1; i < n; i++)
		if ((P[i].v[Y] < P[m].v[Y]) ||
			((P[i].v[Y] == P[m].v[Y]) && (P[i].v[X] > P[m].v[X])))
			m = i;
	fprintf(stderr, "Swapping %d with 0\n", m);
	Swap(0, m); /* Swap P[0] and P[m] */
}

void Swap(int i, int j) {
	tsPoint temp;
	/* Uses swap macro. */

	SWAP(temp, P[i], P[j]);
}

/*---------------------------------------------------------------------
Compare: returns -1,0,+1 if p1 < p2, =, or > respectively;
here "<" means smaller angle.  Follows the conventions of qsort.
---------------------------------------------------------------------*/
int Compare(const void* tpi, const void* tpj) {
	int a;             /* area */
	int x, y;          /* projections of ri & rj in 1st quadrant */
	tPoint pi, pj;
	pi = (tPoint)tpi;
	pj = (tPoint)tpj;

	a = AreaSign(P[0].v, pi->v, pj->v);
	if (a > 0)
		return -1;
	else if (a < 0)
		return 1;
	else { /* Collinear with P[0] */
		x = abs(pi->v[X] - P[0].v[X]) - abs(pj->v[X] - P[0].v[X]);
		y = abs(pi->v[Y] - P[0].v[Y]) - abs(pj->v[Y] - P[0].v[Y]);

		ndelete++;
		if ((x < 0) || (y < 0)) {
			pi->delete = TRUE;
			return -1;
		}
		else if ((x > 0) || (y > 0)) {
			pj->delete = TRUE;
			return 1;
		}
		else { /* points are coincident */
			if (pi->vnum > pj->vnum)
				pj->delete = TRUE;
			else
				pi->delete = TRUE;
			return 0;
		}
	}
}

/*---------------------------------------------------------------------
Pops off top elment of stack s, frees up the cell, and returns new top.
---------------------------------------------------------------------*/
tStack Pop(tStack s) {
	tStack top;

	top = s->next;
	FREE(s);
	return top;
}

/*---------------------------------------------------------------------
Get a new cell, fill it with p, and push it onto the stack.
Return pointer to new stack top.
---------------------------------------------------------------------*/
tStack Push(tPoint p, tStack top) {
	tStack s;

	/* Get new cell and fill it with point. */
	NEW(s, tsStack);
	s->p = p;
	s->next = top;
	return s;
}

void PrintStack(tStack t) {
	if (!t) fprintf(stderr, "Empty stack\n");
	while (t) {
		fprintf(stderr, "vnum=%d\tx=%d\ty=%d\n",
			t->p->vnum, t->p->v[X], t->p->v[Y]);
		t = t->next;
	}
}

/*---------------------------------------------------------------------
Performs the Graham scan on an array of angularly sorted points P.
---------------------------------------------------------------------*/
tStack Graham(void) {
	tStack top;
	int i;
	tPoint p1, p2;  /* Top two points on stack. */

	/* Initialize stack. */
	top = NULL;
	top = Push(&P[0], top);
	top = Push(&P[1], top);

	/* Bottom two elements will never be removed. */
	i = 2;

	while (i < n) {
		fprintf(stderr, "Stack at top of while loop, i=%d, vnum=%d:\n", i, P[i].vnum);
		PrintStack(top);
		if (!top->next) fprintf(stderr, "Error\n"), exit(EXIT_FAILURE);
		p1 = top->next->p;
		p2 = top->p;
		if (Left(p1->v, p2->v, P[i].v)) {
			top = Push(&P[i], top);
			i++;
		}
		else
			top = Pop(top);
		fprintf(stderr, "Stack at bot of while loop, i=%d:\n", i);
		PrintStack(top);
		fputc('\n', stderr);
	}

	return top;
}

/*---------------------------------------------------------------------
Squash removes all elements from P marked delete.
---------------------------------------------------------------------*/
void Squash(void) {
	int i, j;
	i = 0; j = 0;
	while (i < n) {
		if (!P[i].delete) { /* if not marked for deletion */
			Copy(i, j); /* Copy P[i] to P[j]. */
			j++;
		}
		/* else do nothing: delete by skipping. */
		i++;
	}
	n = j;
	fprintf(stderr, "After Squash: n=%d\n", n);
	PrintPoints();
}

void Copy(int i, int j) {
	P[j] = P[i];
}

/*---------------------------------------------------------------------
Returns true iff c is strictly to the left of the directed
line through a to b.
---------------------------------------------------------------------*/
bool Left(tPointi a, tPointi b, tPointi c) {
	return  AreaSign(a, b, c) > 0;
}

/*---------------------------------------------------------------------
Reads in the coordinates of the points from stdin,
puts them into P, and returns n, the number of vertices.
Initializes other fields of point structure.
---------------------------------------------------------------------*/
int ReadPoints(void) {
	int count = 0;

	while ((count < PMAX) && (scanf("%d %d", &P[count].v[X], &P[count].v[Y]) == 2)) {
		P[count].vnum = count;
		P[count].delete = FALSE;
		++count;
	}
	if (count < PMAX)
		fprintf(stderr, "n = %3d vertices read\n", count);
	else {
		fprintf(stderr, "Error in ReadPoints:  too many points; max is %d\n", PMAX - 1);
		exit(EXIT_FAILURE);
	}

	return count;
}

void PrintPoints(void) {
	int i;

	fprintf(stderr, "Points:\n");
	for (i = 0; i < n; i++)
		fprintf(stderr, "vnum=%3d, x=%4d, y=%4d, delete=%d\n",
			P[i].vnum, P[i].v[X], P[i].v[Y], P[i].delete);
}

/*---------------------------------------------------------------------
With t == NULL, writes the SVG header and the points.  Otherwise
writes the hull and closes the file.  SVG's y axis points down, so
everything is drawn inside a group that flips it.
---------------------------------------------------------------------*/
void PrintSVG(tStack t) {
	int i;
	int xmin, ymin, xmax, ymax, w, h;

	if (!t) {
		xmin = xmax = P[0].v[X];
		ymin = ymax = P[0].v[Y];
		for (i = 1; i < n; i++) {
			if (P[i].v[X] > xmax) xmax = P[i].v[X];
			else if (P[i].v[X] < xmin) xmin = P[i].v[X];
			if (P[i].v[Y] > ymax) ymax = P[i].v[Y];
			else if (P[i].v[Y] < ymin) ymin = P[i].v[Y];
		}
		/* One unit of margin on every side, 20 pixels per unit. */
		w = xmax - xmin + 2;
		h = ymax - ymin + 2;
		printf("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"%d\" height=\"%d\" viewBox=\"%d %d %d %d\">\n",
			20 * w, 20 * h, xmin - 1, -ymax - 1, w, h);
		printf("<rect x=\"%d\" y=\"%d\" width=\"%d\" height=\"%d\" fill=\"white\"/>\n",
			xmin - 1, -ymax - 1, w, h);
		printf("<g transform=\"scale(1,-1)\">\n");
		for (i = 0; i < n; i++)
			printf("<circle cx=\"%d\" cy=\"%d\" r=\"0.2\"/>\n", P[i].v[X], P[i].v[Y]);
		return;
	}

	printf("<polygon fill=\"none\" stroke=\"red\" stroke-width=\"0.08\" points=\"");
	while (t) {
		printf("%d,%d ", t->p->v[X], t->p->v[Y]);
		t = t->next;
	}
	printf("\"/>\n</g>\n</svg>\n");
}

int AreaSign(tPointi a, tPointi b, tPointi c) {
	double area2;

	area2 = (b[0] - a[0]) * (double)(c[1] - a[1]) -
		(c[0] - a[0]) * (double)(b[1] - a[1]);
	fprintf(stderr, "AreaSign: area2=%g\n", area2);

	/* The area should be an integer. */
	if (area2 > 0.5)		return  1;
	else if (area2 < -0.5)  return -1;
	else                    return  0;
}