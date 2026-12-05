#ifndef TRIPOD_H
#define TRIPOD_H

/* tripod: compute sup phi(C)/2D(phi) over the counting quasimorphisms phi of
 * length <= ell on a free group, for a homologically trivial chain C.
 * See tripod.cc for the method.  Usage: ./scallop -tripod -h
 */

namespace TRIPOD {
  int tripod(int argc, char* argv[]);
}

#endif
