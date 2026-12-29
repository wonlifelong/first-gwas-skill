"""Run the Linux regression suite and reject unexpected skips."""
import unittest

# Each of these tests must pass without skips in its own real-backend CI job.
BACKEND_TESTS = {
    "test_microbe_abundance.AbundanceTests.test_real_maaslin",
    "test_microbe_isolate.IsolateTests.test_real_pyseer",
    "test_polyploid.PolyploidTests.test_real_backend",
}


def main():
    suite = unittest.defaultTestLoader.discover("tests")
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    unexpected = [(test.id(), reason) for test, reason in result.skipped
                  if test.id() not in BACKEND_TESTS]
    if unexpected:
        for name, reason in unexpected:
            print(f"Unexpected regression skip: {name}: {reason}")
    if not result.wasSuccessful() or unexpected:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
