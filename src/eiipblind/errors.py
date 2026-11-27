"""Custom exceptions; each carries the CLI exit code defined by the command contract."""

from __future__ import annotations


class EiipBlindError(Exception):
    """Base class for all package errors (exit code 1: unexpected error)."""

    exit_code: int = 1


class ConfigError(EiipBlindError):
    """Bad arguments, configuration or profile (exit code 2)."""

    exit_code = 2


class MissingArtifactError(EiipBlindError):
    """A required upstream artifact is missing, e.g. evaluate before train (exit code 3)."""

    exit_code = 3


class ChecksumError(EiipBlindError):
    """A checksum or lock does not match (exit code 4)."""

    exit_code = 4


class BuildGuardError(ChecksumError):
    """The reference genome is not hg19 / GRCh37 (exit code 4)."""


class LeakageError(EiipBlindError):
    """A split leakage audit failed (exit code 5)."""

    exit_code = 5


class PrivacyError(EiipBlindError):
    """A privacy rule was violated (exit code 6)."""

    exit_code = 6
