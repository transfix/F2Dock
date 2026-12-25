cmake_minimum_required(VERSION 3.16)

FILE(GLOB SOURCE_FILES *.cpp)
FILE(GLOB INCLUDE_FILES ../../inc/utils/*.[Hh])

SOURCE_GROUP("Source Files" FILES ${SOURCE_FILES})
SOURCE_GROUP("Header Files" FILES ${HEADER_FILES})

INCLUDE_DIRECTORIES(
  ../../inc/utils
)

ADD_LIBRARY (utils STATIC ${SOURCE_FILES} ${INCLUDE_FILES})

# f_printf reports what it writes to a job's message_sink, so utils needs the
# messages leaf. f2dock-messages links nothing itself, so this adds no cycle,
# and its PUBLIC include directory is what puts inc/ on this library's path.
target_link_libraries(utils PUBLIC f2dock-messages)
