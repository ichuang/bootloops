"""`ftqc.hooks`: every declared service resolves, and an unknown one is a named error."""

import importlib
import unittest

import ftqc  # noqa: F401  (installs the providers)
from ftqc import hooks, services


class HooksTest(unittest.TestCase):
    def test_unknown_service_is_a_named_error(self):
        with self.assertRaisesRegex(LookupError, "FTQC-SERVICE-MISSING: no provider for 'no_such'"):
            hooks.service("no_such")

    def test_every_provider_and_moved_name_exists(self):
        for name, (module, function) in services.PROVIDERS.items():
            self.assertTrue(callable(getattr(importlib.import_module(module), function)), name)
            self.assertTrue(callable(hooks.service(name)), name)
        for (module, name), new in services.MOVED_NAMES.items():
            self.assertIs(getattr(importlib.import_module(module), name), getattr(importlib.import_module(new), name))


if __name__ == "__main__":
    unittest.main()
