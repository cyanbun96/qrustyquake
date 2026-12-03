#if !defined(SET_GLIBC_LINK_VERSIONS_HEADER) && !defined(__ASSEMBLER__)
#define SET_GLIBC_LINK_VERSIONS_HEADER

// 2.27
__asm__(".symver expf,expf@GLIBC_2.0");
__asm__(".symver logf,logf@GLIBC_2.0");
__asm__(".symver powf,powf@GLIBC_2.0");
__asm__(".symver memfd_create,memfd_create@GLIBC_WRAP_ERROR_SYMBOL_NOT_PRESENT_IN_REQUESTED_VERSION");

// 2.28. with large file support fcntl is fcntl64; the old fcntl handles the
// 64-bit lock commands too
__asm__(".symver fcntl64,fcntl@GLIBC_2.0");

// 2.29
__asm__(".symver exp,exp@GLIBC_2.0");
__asm__(".symver log,log@GLIBC_2.0");
__asm__(".symver pow,pow@GLIBC_2.0");
__asm__(".symver posix_spawn_file_actions_addchdir_np,posix_spawn_file_actions_addchdir_np@GLIBC_WRAP_ERROR_SYMBOL_NOT_PRESENT_IN_REQUESTED_VERSION");

// 2.30
__asm__(".symver sem_clockwait,sem_clockwait@GLIBC_WRAP_ERROR_SYMBOL_NOT_PRESENT_IN_REQUESTED_VERSION");

#endif
