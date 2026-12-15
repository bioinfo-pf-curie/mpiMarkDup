#include <stdarg.h>
#include <stddef.h>
#include <setjmp.h>
#include <cmocka.h>
#include <mpi.h>
#include <stdint.h>
#include <limits.h>
#include "mpiSortUtils.h"

static void empty_list(void **state) {
    (void)state;
    skip_list list;
    assert_int_equal(Create(&list), SUCCESS);
    assert_int_equal(Destroy(&list), SUCCESS);
    assert_false(Exist(list));
    assert_null(list.head);
    assert_null(list.tail);
    assert_int_equal(Destroy(&list), ERROR_DESTROY);
}

static void populated_list(void **state) {
    (void)state;
    skip_list list;
    bool found;
    assert_int_equal(Create(&list), SUCCESS);
    for (int i = 0; i < 100; i++) {
        assert_int_equal(Insert(&list, i), SUCCESS);
    }
    assert_int_equal(Search(list, 42, &found), SUCCESS);
    assert_true(found);
    assert_int_equal(Destroy(&list), SUCCESS);
    assert_false(Exist(list));
}

static void full_width_offsets(void **state) {
    (void)state;
    skip_list list;
    bool found;
    int cost, length;
    const size_t values[] = {0, 1, (size_t)INT_MAX, (size_t)INT_MAX + 1,
                             SIZE_MAX - 1, SIZE_MAX};
    assert_int_equal(Create(&list), SUCCESS);
    for (size_t i = 0; i < sizeof(values) / sizeof(values[0]); i++)
        assert_int_equal(Insert(&list, values[i]), SUCCESS);
    assert_int_equal(Insert(&list, SIZE_MAX), SUCCESS);
    for (size_t i = 0; i < sizeof(values) / sizeof(values[0]); i++) {
        assert_int_equal(Search(list, values[i], &found), SUCCESS);
        assert_true(found);
        assert_int_equal(Cost_Search(list, values[i], &cost), SUCCESS);
    }
#if SIZE_MAX > UINT32_MAX
    const size_t large = ((size_t)UINT32_MAX + 1) + 1;
    assert_int_equal(Search(list, large, &found), SUCCESS);
    assert_false(found);
    assert_int_equal(Insert(&list, large), SUCCESS);
    assert_int_equal(Search(list, large, &found), SUCCESS);
    assert_true(found);
    assert_int_equal(Delete(&list, large), SUCCESS);
    assert_int_equal(Search(list, 1, &found), SUCCESS);
    assert_true(found);
    assert_int_equal(Search(list, large, &found), SUCCESS);
    assert_false(found);
#endif
    assert_int_equal(Delete(&list, 0), SUCCESS);
    assert_int_equal(Delete(&list, SIZE_MAX), SUCCESS);
    assert_int_equal(Search(list, SIZE_MAX, &found), SUCCESS);
    assert_false(found);
    assert_int_equal(Length(list, &length), SUCCESS);
    assert_int_equal(length, 4);
    assert_int_equal(Destroy(&list), SUCCESS);
}

static void mixed_operations(void **state) {
    (void)state;
    skip_list list;
    int counts[64] = {0};
    bool found;
    assert_int_equal(Create(&list), SUCCESS);
    srand(12345);
    for (int step = 0; step < 3000; step++) {
        unsigned int slot = (unsigned int)rand() % 64;
        size_t key = SIZE_MAX - slot;
        if (rand() % 3) {
            assert_int_equal(Insert(&list, key), SUCCESS);
            counts[slot]++;
        } else {
            assert_int_equal(Delete(&list, key), SUCCESS);
            counts[slot] = 0;
        }
        for (unsigned int i = 0; i < 64; i++) {
            assert_int_equal(Search(list, SIZE_MAX - i, &found), SUCCESS);
            assert_int_equal(found, counts[i] != 0);
        }
    }
    assert_int_equal(Destroy(&list), SUCCESS);
}

static void count_limit(void **state) {
    (void)state;
    skip_list list;
    assert_int_equal(Create(&list), SUCCESS);
    list.nElems = INT_MAX;
    assert_int_equal(Insert(&list, 123), ERROR_CREATION);
    list.nElems = 0;
    assert_int_equal(Destroy(&list), SUCCESS);
}

int main(void) {
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(empty_list),
        cmocka_unit_test(populated_list),
        cmocka_unit_test(full_width_offsets),
        cmocka_unit_test(mixed_operations),
        cmocka_unit_test(count_limit),
    };
    return cmocka_run_group_tests(tests, NULL, NULL);
}
