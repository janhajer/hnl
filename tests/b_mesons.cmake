# Smoke test of b-mesons in one mode: cmake -DEXE=<b-mesons> -DMODE=<0-3> -DDIR=<scratch dir> -P b_mesons.cmake
# Runs a few events (with HNL_FATAL_WARNINGS, so any hnl::warn() fails) and checks what the Readme promises for the mode:
# the parents that get HNL channels, those of the HNLs written out, and a well-formed csv.

cmake_minimum_required(VERSION 3.15)
file(REMOVE_RECURSE "${DIR}")
file(MAKE_DIRECTORY "${DIR}")
execute_process(COMMAND "${CMAKE_COMMAND}" -E env HNL_FATAL_WARNINGS=1 "${EXE}" 1 1e-4 200 ${MODE} 1
                WORKING_DIRECTORY "${DIR}" RESULT_VARIABLE result OUTPUT_VARIABLE output ERROR_VARIABLE output)
if(NOT result EQUAL 0)
    message(FATAL_ERROR "b-mesons mode ${MODE} failed (${result}):\n${output}")
endif()

if(MODE EQUAL 3)
    set(allowed 15) # only the taus have HNL channels, all hadrons decay as in the SM
elseif(MODE EQUAL 0)
    set(allowed 511 521 531 541 5122 5132 5232 15)
else()
    set(allowed 511 521 531 541 5122 5132 5232) # b hadrons only
endif()

# parents with HNL channels, as printed: "BR( 511 -> N X) = ..."
string(REGEX MATCHALL "BR\\( [0-9]+ -> N X\\)" lines "${output}")
if(NOT lines)
    message(FATAL_ERROR "b-mesons mode ${MODE}: no parent with HNL channels\n${output}")
endif()
foreach(line IN LISTS lines)
    string(REGEX MATCH "[0-9]+" id "${line}")
    if(NOT id IN_LIST allowed)
        message(FATAL_ERROR "b-mesons mode ${MODE}: ${id} has HNL channels, only ${allowed} may")
    endif()
endforeach()

# csv: header, rows weight,parent,... with a positive weight and an allowed parent, the cross section as the last line
file(STRINGS "${DIR}/b-mesons-1.csv" rows)
list(LENGTH rows size)
if(size LESS 2)
    message(FATAL_ERROR "b-mesons mode ${MODE}: csv too short")
endif()
list(GET rows 0 header)
if(NOT header MATCHES "^weight_pb,parent,")
    message(FATAL_ERROR "b-mesons mode ${MODE}: header ${header}")
endif()
list(POP_BACK rows sigma)
if(NOT sigma MATCHES "^#sigma_pb_per_event,[0-9.e+-]+$")
    message(FATAL_ERROR "b-mesons mode ${MODE}: last line ${sigma}")
endif()
list(POP_FRONT rows)
foreach(row IN LISTS rows)
    string(REPLACE "," ";" fields "${row}")
    list(GET fields 0 weight)
    list(GET fields 1 parent)
    if(NOT parent IN_LIST allowed OR NOT weight MATCHES "^[0-9]" OR weight EQUAL 0)
        message(FATAL_ERROR "b-mesons mode ${MODE}: row ${row}")
    endif()
endforeach()
