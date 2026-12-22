"""Blind split of nights (preregistration.md section 3).

A night (UTC date of the UW tarball, YYYYMMDD) is a tuning night when
int(sha256("palomar-now-2026-12-22:" + YYYYMMDD), 16) % 10 == 0. Every other night is in the
main sample, which stays closed at candidate level until the cuts are frozen.
"""
from __future__ import annotations

import hashlib

SALT = "palomar-now-2026-12-22:"


def is_tuning(night: str) -> bool:
    return int(hashlib.sha256((SALT + night).encode()).hexdigest(), 16) % 10 == 0
