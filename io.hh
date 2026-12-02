#pragma once

#include <cstdlib>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace hnl {

inline void print() {
    std::clog << std::endl;
}

template<typename Object, typename ... Arguments>
void print(Object const& object, Arguments ... arguments) {
    std::clog << std::boolalpha << std::scientific << object << ' ';
    print(arguments ...);
}

// Something that should not happen: a fallback (no form factors, unknown meson), a failed integration, a weight above
// the maximum. Printed; thrown if the environment variable HNL_FATAL_WARNINGS is set, as ctest does, so that every test
// fails on it.
template<typename ... Arguments>
void warn(Arguments const& ... arguments) {
    std::ostringstream stream;
    stream << std::boolalpha << std::scientific << "warning:";
    ((stream << ' ' << arguments), ...);
    if (std::getenv("HNL_FATAL_WARNINGS")) throw std::runtime_error(stream.str());
    std::clog << stream.str() << std::endl;
}

}
