#pragma once
#include <cmath>
#include <algorithm>
enum BoundCond { DIRICHLET, NEUMANN };
struct ParamDBT { double RE_NR; int FLOW_PROBLEM_TYPE; };
struct TimeDBT { double CURRENTTIME; };
struct TDatabase { static ParamDBT* ParamDB; static TimeDBT* TimeDB; };
