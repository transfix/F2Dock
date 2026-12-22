cmake_minimum_required(VERSION 3.16)

# -- f2dock-messages: where the engine and its filters send their messages --
#
# say() and sayf() were part of the engine when they were only the engine's,
# but the filter libraries now call them too, and those libraries are linked
# by programs that do not link the engine at all -- FilterOutput, GB-Rerank
# and the per-filter unit tests. Leaving the definitions in the engine made
# those programs fail to link with an unresolved f2dock::sayf, and the engine
# cannot be put on the filters' link line because the engine already links
# the filters: that is a cycle.
#
# So this is a leaf, below everything that reports anything. It depends on
# nothing but the standard library, and the sink interface it implements is
# declared in inc/f2dock/Messages.h, which is where callers still include it
# from.

FILE(GLOB SOURCE_FILES *.cpp)
FILE(GLOB INCLUDE_FILES ../../inc/f2dock/Messages.h)

SOURCE_GROUP("Source Files" FILES ${SOURCE_FILES})
SOURCE_GROUP("Header Files" FILES ${INCLUDE_FILES})

ADD_LIBRARY (f2dock-messages STATIC ${SOURCE_FILES} ${INCLUDE_FILES})

# PUBLIC: anything linking this gets inc/ on its include path, so a filter
# library needs no include directories of its own for Messages.h.
target_include_directories(f2dock-messages PUBLIC
  ${CMAKE_SOURCE_DIR}/inc
)
