#pragma once
#include "cv.hpp"
#include <vector>
#include <chrono>
#include <fstream>
const I rail=1.8, halfrail=.9;
const I resistor=20+I(1e-9);
I sym(I x){return {-x.b,x.b};}
double mag(I x){return max(abs(x.a),abs(x.b));}
