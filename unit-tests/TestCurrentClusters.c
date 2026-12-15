#include <stdarg.h>
#include <stddef.h>
#include <setjmp.h>
#include <cmocka.h>

#include "markDuplicates.h"

static void library_names(void **state) {
    (void) state;
    char header[] = "@HD\tVN:1.6\n@RG\tID:r1\tLB:lib1\n"
                    "@RG\tID:r2\tLB:lib2\n@RG\tID:r3\tLB:lib1\n";
    lbInfo libraries;
    initLbInfo(&libraries, header);
    assert_int_equal(libraries.lbNum, 4);
    assert_string_equal(libraries.lbList[0], "lib1");
    assert_string_equal(libraries.lbList[1], "lib2");
    assert_string_equal(libraries.lbList[2], "unknown");
    assert_string_equal(libraries.lbList[3], "unmapped");
    freeLbInfo(&libraries);
}

static void external_mates(void **state) {
    (void) state;
    readInfo reads[5] = {{0}};
    llist_t *list = llist_create();
    size_t count = 0;
    assert_int_equal(countExternalMateInList(list, &count), 0);
    assert_int_equal(count, 0);
    reads[0].check_with_bruck = 1;
    reads[2].check_with_bruck = 1;
    reads[4].check_with_bruck = 2;
    for (int i = 0; i < 5; i++) llist_append(list, &reads[i]);
    assert_int_equal(countExternalMateInList(list, &count), 0);
    assert_int_equal(count, 2);
    llist_clear(list);
    llist_destruct(list);
}

static void duplicate_cluster_comparison(void **state) {
    (void) state;
    readInfo a = {0}, b = {0};
    a.readLb = b.readLb = 1;
    a.readChromosome = b.readChromosome = 2;
    a.unclippedCoordPos = b.unclippedCoordPos = 100;
    a.mateChromosome = b.mateChromosome = 3;
    a.coordMatePos = b.coordMatePos = 200;
    a.orientation = b.orientation = 1;
    assert_true(areComparableForDuplicates(&a, &b, 1));
    b.readLb++;
    assert_false(areComparableForDuplicates(&a, &b, 1));
    b = a; b.readChromosome++;
    assert_false(areComparableForDuplicates(&a, &b, 1));
    b = a; b.unclippedCoordPos++;
    assert_false(areComparableForDuplicates(&a, &b, 1));
    b = a; b.orientation++;
    assert_false(areComparableForDuplicates(&a, &b, 1));
    b = a; b.mateChromosome++;
    assert_false(areComparableForDuplicates(&a, &b, 1));
    b = a; b.coordMatePos++;
    assert_false(areComparableForDuplicates(&a, &b, 1));
}

static void fragment_cluster_best_quality(void **state) {
    (void) state;
    readInfo reads[3] = {{0}};
    llist_t *list = llist_create();
    int duplicates = 0;
    reads[0].phred_score = 10;
    reads[1].phred_score = 30;
    reads[2].phred_score = 20;
    for (int i = 0; i < 3; i++) llist_append(list, &reads[i]);
    markDuplicateFragments(list, &duplicates, 0);
    assert_int_equal(duplicates, 2);
    assert_true(reads[0].d);
    assert_false(reads[1].d);
    assert_true(reads[2].d);
    for (int i = 0; i < 3; i++) assert_true(reads[i].checked);
    llist_clear(list);
    llist_destruct(list);
}

int main(void) {
    const struct CMUnitTest tests[] = {
        cmocka_unit_test(library_names),
        cmocka_unit_test(external_mates),
        cmocka_unit_test(duplicate_cluster_comparison),
        cmocka_unit_test(fragment_cluster_best_quality),
    };
    return cmocka_run_group_tests(tests, NULL, NULL);
}
