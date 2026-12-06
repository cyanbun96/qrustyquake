# Writes the commit being built to OUT for src/version.c. CMakeLists.txt runs
# it on every build; OUT is only rewritten, and version.c only rebuilt, when
# the commit or its edits change. src/Makefile does the same in shell.
# dos/build-dos.sh builds from an archive with no .git, so it hands over
# QQ_COMMIT, QQ_DESCRIBE and QQ_MODIFIED in the environment instead
cmake_minimum_required(VERSION 3.22)
set(commit "")
set(describe "")
set(modified 0)
if(NOT "$ENV{QQ_COMMIT}" STREQUAL "")
	set(commit "$ENV{QQ_COMMIT}")
	set(describe "$ENV{QQ_DESCRIBE}")
	if("$ENV{QQ_MODIFIED}" STREQUAL "1")
		set(modified 1)
	endif()
elseif(EXISTS "${SRC}/.git") # not a parent's, for a tree unpacked in one
	if(NOT GIT) # cross toolchains can hide it from find_package
		set(GIT git)
	endif()
	set(ENV{GIT_OPTIONAL_LOCKS} 0) # so status doesn't rewrite the index
	execute_process(COMMAND "${GIT}" rev-parse HEAD
		WORKING_DIRECTORY "${SRC}" RESULT_VARIABLE failed
		OUTPUT_VARIABLE commit OUTPUT_STRIP_TRAILING_WHITESPACE
		ERROR_QUIET)
	if(failed)
		set(commit "")
	else()
		execute_process(COMMAND "${GIT}" describe --tags
			--match "v[0-9]*" WORKING_DIRECTORY "${SRC}"
			OUTPUT_VARIABLE describe
			OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
		# untracked files don't count, and neither do the docs
		execute_process(COMMAND "${GIT}" status --porcelain -uno
			-- . ":!docs" ":!*.md"
			WORKING_DIRECTORY "${SRC}" RESULT_VARIABLE failed
			OUTPUT_VARIABLE status ERROR_QUIET)
		if(failed OR NOT status STREQUAL "")
			set(modified 1)
		endif()
	endif()
endif()
file(CONFIGURE OUTPUT "${OUT}" CONTENT [[
#define QQ_COMMIT "@commit@"
#define QQ_DESCRIBE "@describe@"
#define QQ_MODIFIED @modified@
]] @ONLY)
