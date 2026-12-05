#include <iostream>

#include "scylla/scylla.h"
#include "gallop/gallop.h"
#include "trollop/trollop.h"
#include "scabble/scabble.h"
#include "hallop/hallop.h"
#include "tripod/tripod.h"

int main(int argc, char* argv[]) {

  enum {CYCLIC, LOCAL, TRAIN, BALL, HYP, TRIPOD} comp_func;
  char** arg_array = NULL;
  int num_args;
  
  if (argc < 2 || std::string(argv[1]) == "-h") {
    std::cout << "Scallop\n";
    std::cout << "Usage: ./scallop [-cyclic, -nonrigorous, -local, -train, -tripod, -ball, -hyp] <option-specific arguments>\n";
    std::cout << "Enter ./scallop <option> -h (e.g. ./scallop -cyclic -h) for specific info\n";
    std::cout << "\t-cyclic (default if no option is given):\n";
    std::cout << "\t\tCompute scl in free products of cyclic groups (rigorous)\n";
    std::cout << "\n";
    std::cout << "\t-nonrigorous:\n";
    std::cout << "\t\tThe original scallop algorithm for free groups: often faster in small rank,\n";
    std::cout << "\t\tbut in general only an upper bound for scl.  The same as -local with no options.\n";
    std::cout << "\n";
    std::cout << "\t-local:\n";
    std::cout << "\t\tFind a minimal surface satisfying local contraints (nonrigorous in general).\n";
    std::cout << "\n";
    std::cout << "\t-train:\n";
    std::cout << "\t\tCompute with traintracks\n";
    std::cout << "\n";
    std::cout << "\t-tripod:\n";
    std::cout << "\t\tCompute sup phi(C)/2D(phi) over counting quasimorphisms of bounded length,\n";
    std::cout << "\t\tby tripods (exact; much faster than -train -sup, which now calls it)\n";
    std::cout << "\n";
    std::cout << "\t-ball:\n";
    std::cout << "\t\tCompute a ball in the scl norm in a free product of cyclic groups\n";
    std::cout << "\n";
    std::cout << "\t-hyp:\n";
    std::cout << "\t\tCompute with relators (probably a surface group)\n";
    return 0;
  }
  
  if (argv[1][0] != '-') {
    // no mode given: the rigorous algorithm, exactly as with -cyclic
    comp_func = CYCLIC;
    arg_array = &argv[1];
    num_args = argc-1;
  } else if (std::string(argv[1]) == "-nonrigorous") {
    comp_func = LOCAL;
    arg_array = &argv[2];
    num_args = argc-2;
  } else if (std::string(argv[1]) == "-tripod") {
    // tested before the first-letter dispatch, which would read -t as -train
    comp_func = TRIPOD;
    arg_array = &argv[2];
    num_args = argc-2;
  } else if (argv[1][1] == 't') {
    comp_func = TRAIN;
    arg_array = &argv[2];
    num_args = argc-2;
  } else if (argv[1][1] == 'l') {
    comp_func = LOCAL;
    arg_array = &argv[2];
    num_args = argc-2;
  } else if (argv[1][1] == 'c') {
    comp_func = CYCLIC;
    arg_array = &argv[2];
    num_args = argc-2;
  } else if (argv[1][1] == 'b') {
    comp_func = BALL;
    arg_array = &argv[2];
    num_args = argc-2;
  } else if (argv[1][1] == 'h') {
    comp_func = HYP;
    arg_array = &argv[2];
    num_args = argc-2;
  } else {
    // an option but no mode: also the rigorous algorithm, as with -cyclic
    comp_func = CYCLIC;
    arg_array = &argv[1];
    num_args = argc-1;
  }
  
  switch (comp_func) {
    case CYCLIC:
      SCYLLA::scylla(num_args, arg_array);
      break;
    case LOCAL:
      GALLOP::gallop(num_args, arg_array);
      break;
    case TRAIN:
      TROLLOP::trollop(num_args, arg_array);
      break;
    case BALL:
      SCABBLE::scabble(num_args, arg_array);
      break;
    case HYP:
      HALLOP::hallop(num_args, arg_array);
      break;
    case TRIPOD:
      return TRIPOD::tripod(num_args, arg_array);
  }
  
  return 0;
}
    
