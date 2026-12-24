#pragma once

#include <stdio.h>   /* printf */
#include <stdlib.h>  /* malloc, free, exit */

#define SWAP(t, x, y) do { (t) = (x); (x) = (y); (y) = (t); } while (0)

#define NEW(p, type) do { \
    if (((p) = (type *) malloc(sizeof(type))) == NULL) { \
        fprintf(stderr, "NEW: Out of Memory!\n"); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

#define FREE(p) do { if (p) { free(p); (p) = NULL; } } while (0)

#define ADD(head, p) do { \
    if (head) { \
        (p)->next = (head); \
        (p)->prev = (head)->prev; \
        (head)->prev = (p); \
        (p)->prev->next = (p); \
    } else { \
        (head) = (p); \
        (head)->next = (head)->prev = (p); \
    } \
} while (0)

#define DELETE(head, p) do { \
    if (head) { \
        if ((head) == (head)->next) \
            (head) = NULL; \
        else if ((p) == (head)) \
            (head) = (head)->next; \
        (p)->next->prev = (p)->prev; \
        (p)->prev->next = (p)->next; \
        FREE(p); \
    } \
} while (0)