"""Text of a message that lists several points, grouped by type (MATLAB gravitas_format_message)."""

from __future__ import annotations

from dataclasses import dataclass, field

WIDTH = 72


@dataclass
class Group:
    title: str
    rows: list[str] = field(default_factory=list)


def join_names(names) -> str:
    names = list(names)
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def format_message(intro: str, groups, max_rows: int = 10) -> str:
    """One heading per group with its rows below, indented; '%d' and '%s' of the intro take the number of groups."""
    groups = [g for g in groups if g.title]
    n = len(groups)
    if n == 1:
        intro = intro.replace("these %d %s", "this point")
    intro = intro.replace("%d", str(n)).replace("%s", "point" if n == 1 else "points")
    lines = _wrap(intro, "", "")
    for k, group in enumerate(groups, start=1):
        lines.append("")
        lines += _wrap(group.title, "", "") if n == 1 else _wrap(f"{k}. {group.title}", "", "    ")
        for row in group.rows[:max_rows]:
            lines += _wrap(row, "      ", "      ")
        if len(group.rows) > max_rows:
            lines.append(f"      ... and {len(group.rows) - max_rows} more")
    return "\n".join(lines)


def _wrap(text: str, first_indent: str, next_indent: str) -> list[str]:
    lead = text[: len(text) - len(text.lstrip(" "))]
    lines, current, start = [], first_indent + lead, len(first_indent + lead)
    for word in text.strip().split(" "):
        if len(current) > start and len(current) + 1 + len(word) > WIDTH:
            lines.append(current)
            current = next_indent + lead
            start = len(current)
        current += (" " if len(current) > start else "") + word
    return lines + [current]
