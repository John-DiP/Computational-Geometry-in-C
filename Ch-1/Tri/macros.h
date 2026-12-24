#pragma once

#include <stdio.h>   /* printf */
#include <stdlib.h>  /* malloc, exit */

#define NEW(p, type) do { \
    if (((p) = (type *) malloc(sizeof(type))) == NULL) { \
        printf("NEW: Out of Memory!\n"); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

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