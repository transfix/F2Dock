cmake_minimum_required(VERSION 3.16)

FILE(GLOB SOURCE_FILES *.cpp)
FILE(GLOB INCLUDE_FILES ../../inc/fast-hydro/*.[Hh])

SOURCE_GROUP("Source Files" FILES ${SOURCE_FILES})
SOURCE_GROUP("Header Files" FILES ${HEADER_FILES})

INCLUDE_DIRECTORIES(
  ../../inc
  ../../inc/fast-hydro
)

ADD_LIBRARY (fast-hydro STATIC ${SOURCE_FILES} ${INCLUDE_FILES})

# This filter reports progress and errors through a f2dock::message_sink,
# so it needs say()/sayf(). PUBLIC, so a program linking this library
# gets them without naming them.
TARGET_LINK_LIBRARIES(fast-hydro PUBLIC f2dock-messages)

