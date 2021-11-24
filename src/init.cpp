// Copyright (C) 2010 Niclas Jansson.
// Licensed under the GNU LGPL Version 2.1.
//
// First added:  2010-03-23
// Last changed: 2010-03-23


#include <stdlib.h>
#include <stdio.h>
#include <unistd.h>
#include <errno.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <unistd.h>
#include <dolfin.h>
#include "unicorn_config.h"
#include "UniParameters.h"
#include "init.h"

using namespace dolfin;
using namespace dolfin::unicorn;

//-----------------------------------------------------------------------------
void unicorn::unicorn_init(int& argc, char* argv[], Mesh& mesh,
			   Checkpoint& chkp, long& w_limit, int& iter, 
			   Mesh*& structure_mesh)
{
  
}
//-----------------------------------------------------------------------------
