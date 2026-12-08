from __future__ import annotations

import math
import json
from typing import Any


class ValidationError(ValueError):
    pass


def load_json(value: str | bytes) -> Any:
    def unique_pairs(pairs):
        result = {}
        for key, item in pairs:
            if key in result:
                raise ValidationError(f"duplicate JSON key: {key}")
            result[key] = item
        return result
    def invalid_constant(value):
        raise ValidationError(f"non-finite JSON constant: {value}")
    try:
        return json.loads(value, object_pairs_hook=unique_pairs, parse_constant=invalid_constant)
    except RecursionError as exc:
        raise ValidationError("JSON nesting exceeds supported depth") from exc


def object_value(value: Any, name: str) -> dict[str, Any]:
    if not isinstance(value, dict):
        raise ValidationError(f"{name} must be an object")
    return value


def text_value(value: Any, name: str, *, empty: bool = False) -> str:
    if not isinstance(value, str) or (not empty and not value.strip()):
        raise ValidationError(f"{name} must be a {'possibly empty ' if empty else 'nonempty '}string")
    if len(value) > 4096:
        raise ValidationError(f"{name} is too long")
    return value


def bool_value(value: Any, name: str) -> bool:
    if type(value) is not bool:
        raise ValidationError(f"{name} must be a JSON boolean, not text or a number")
    return value


def strings_value(value: Any, name: str) -> tuple[str, ...]:
    if not isinstance(value, list) or len(value) > 128:
        raise ValidationError(f"{name} must be an array of at most 128 strings")
    result = tuple(text_value(item, name) for item in value)
    if len(result) != len(set(result)):
        raise ValidationError(f"{name} must not contain duplicates")
    return result


def unit_value(value: Any, name: str) -> float | None:
    if value is None:
        return None
    # Check bounds before float conversion; huge JSON integers can overflow
    # math.isfinite even though they should simply be rejected as out of range.
    if type(value) not in (int, float) or not 0 <= value <= 1:
        raise ValidationError(f"{name} must be null or a finite JSON number between 0 and 1")
    return float(value)


def known_keys(data: dict[str, Any], allowed: set[str], name: str) -> None:
    unknown = set(data) - allowed
    if unknown:
        raise ValidationError(f"{name} contains unsupported fields: {', '.join(sorted(unknown))}")
