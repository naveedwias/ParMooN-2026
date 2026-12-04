#pragma once
#include <iostream>
#include <stdexcept>
namespace Output { template<int L = 1, typename... A> void print(A... a) { (std::cout << ... << a) << "\n"; } }
template<typename... A> [[noreturn]] void ErrThrow(A... a) { std::cerr << "ERR "; (std::cerr << ... << a) << "\n"; throw std::runtime_error("err"); }
