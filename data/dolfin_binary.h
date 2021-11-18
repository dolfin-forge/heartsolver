#ifndef __DOLFIN_BINARY_H
#define __DOLFIN_BINARY_H

#include <stdint.h>

#define BINARY_MAGIC 0xBABE
#define FNAME_LENGTH 256

enum { BINARY_MESH_DATA,
       BINARY_VECTOR_DATA,
       BINARY_FUNCTION_DATA,
       BINARY_MESH_FUNCTION_DATA};

typedef struct {
  size_t32_t magic;
  size_t32_t bendian;
  size_t32_t pe_size;
  size_t32_t type;
} BinaryFileHeader;

typedef struct {
  size_t32_t dim;
  size_t32_t size;
  double t;
  char name[FNAME_LENGTH];     
} BinaryFunctionHeader;

#endif

