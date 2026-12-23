"""The fixed values: defaults and bounds against the limits of the list this tool answers, and the closed list of refusal codes."""
import unittest

from sasa_spread import rules

CODES = ['structure-refused', 'bad-option', 'model-not-found', 'altloc-present', 'empty-selection', 'no-radius', 'atoms-coincide',
         'too-many-atoms', 'too-many-groups', 'too-much-work', 'degenerate-geometry']


class Defaults(unittest.TestCase):
    def test_the_default_run_has_at_least_two_thousand_points_and_sixteen_rotations(self):
        self.assertGreaterEqual(rules.DEFAULTS['points'], 2000)
        self.assertGreaterEqual(rules.DEFAULTS['rotations'], 16)

    def test_the_lowest_points_and_rotations_outside_a_preview_are_the_same_numbers(self):
        self.assertEqual(rules.BOUNDS['points'][0], 2000)
        self.assertEqual(rules.BOUNDS['rotations'][0], 16)
        self.assertEqual(rules.BOUNDS['rotations'][1], 256)

    def test_the_default_is_sampled_and_the_default_probe_is_the_water_probe(self):
        self.assertEqual(rules.DEFAULTS['method'], 'sampled')
        self.assertEqual(rules.DEFAULTS['probe'], 1.4)

    def test_every_default_is_inside_its_bounds(self):
        d, b = rules.DEFAULTS, rules.BOUNDS
        self.assertTrue(b['probe'][0] <= d['probe'] <= b['probe'][1])
        self.assertTrue(b['points'][0] <= d['points'] <= b['points'][1])
        self.assertTrue(b['rotations'][0] <= d['rotations'] <= b['rotations'][1])
        self.assertTrue(b['seed'][0] <= d['seed'] <= b['seed'][1])
        self.assertIn(d['method'], rules.METHODS)
        self.assertIn(d['altloc'], rules.ALTLOCS)
        self.assertIn(d['hydrogens'], rules.HYDROGENS)
        self.assertIn(d['waters'], rules.WATERS_OPTION)
        self.assertIn(d['groups'], rules.GROUPS)

    def test_every_bound_has_its_lower_value_not_above_its_upper(self):
        for key, (lo, hi) in rules.BOUNDS.items():
            self.assertLessEqual(lo, hi, key)

    def test_a_preview_may_go_below_the_minimums_and_not_above_the_maximums(self):
        b = rules.BOUNDS
        self.assertLess(b['points_preview'][0], b['points'][0])
        self.assertLess(b['rotations_preview'][0], b['rotations'][0])
        self.assertEqual(b['points_preview'][1], b['points'][1])
        self.assertEqual(b['rotations_preview'][1], b['rotations'][1])

    def test_the_default_does_not_remove_a_thing_without_saying_it(self):
        self.assertEqual((rules.DEFAULTS['hydrogens'], rules.DEFAULTS['waters']), ('remove', 'remove'))
        self.assertEqual(rules.DEFAULTS['altloc'], 'first')


class TheCodes(unittest.TestCase):
    def test_the_list_of_codes_is_closed_and_is_this_one(self):
        self.assertEqual(sorted(rules.CODES), sorted(CODES))

    def test_every_code_has_a_sentence(self):
        for code, text in rules.CODES.items():
            self.assertTrue(text.endswith('.'), code)
            self.assertGreater(len(text), 20, code)

    def test_the_codes_are_lower_case_words_with_hyphens(self):
        for code in rules.CODES:
            self.assertRegex(code, r'^[a-z]+(-[a-z]+)+$')


class TheLists(unittest.TestCase):
    def test_what_is_not_done_has_unique_ids_and_reasons(self):
        ids = [n['id'] for n in rules.NOT_DONE]
        self.assertEqual(len(ids), len(set(ids)))
        for n in rules.NOT_DONE:
            self.assertGreater(len(n['reason']), 20)

    def test_the_water_and_hydrogen_names(self):
        self.assertIn('HOH', rules.WATERS)
        self.assertEqual(rules.HYDROGEN, ('H', 'D'))

    def test_the_nearest_two_atoms_may_be_is_a_tenth_of_an_angstrom(self):
        self.assertEqual(rules.MIN_DISTANCE, 0.1)

    def test_the_limits_are_whole_positive_numbers(self):
        for key, value in rules.LIMITS.items():
            self.assertIsInstance(value, int, key)
            self.assertGreater(value, 0, key)


if __name__ == '__main__':
    unittest.main()
