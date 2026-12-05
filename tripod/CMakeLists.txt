target_sources(scalloplib PRIVATE tripod.cc)
target_sources(scalloplib PUBLIC FILE_SET scalloplib_headers TYPE HEADERS FILES tripod.h)
target_include_directories(scalloplib PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
