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
  std::size_t32_t magic;
  std::size_t32_t bendian;
  std::size_t32_t pe_size;
  std::size_t32_t type;
} BinaryFileHeader;

typedef struct {
  std::size_t32_t dim;
  std::size_t32_t size;
  double t;
  char name[FNAME_LENGTH];     
} BinaryFunctionHeader;

#endif

