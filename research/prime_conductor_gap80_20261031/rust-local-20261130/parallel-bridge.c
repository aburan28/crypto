/* Primitive backend configuration only; all constructor logic remains Rust. */
#include "../native/rust_flint_bridge.c"

__attribute__((constructor))
static void conductor_request_four_threads(void) {
    flint_set_num_threads(4);
}

#ifdef CONDUCTOR_THREAD_REPORT
#include <stdio.h>
int main(void) {
    int count = flint_get_num_threads();
    printf("%d\n", count);
    return count == 4 ? 0 : 2;
}
#endif
