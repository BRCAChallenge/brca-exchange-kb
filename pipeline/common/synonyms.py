"""Read and write the comma-delimited variant.Synonyms column."""

import re
from typing import Dict, Iterable, List, Optional

SEPARATOR = ','
MISSING = '-'

# Rows written before the delimiter was standardized may still use '|'
_SPLIT_RE = re.compile(r'[,|]')


def split_synonyms(value: Optional[str]) -> List[str]:
    """Return the synonyms in a stored value, without blanks or '-'."""
    terms = (term.strip() for term in _SPLIT_RE.split(value or ''))
    return [term for term in terms if term and term != MISSING]


def join_synonyms(*term_lists: Iterable[str]) -> str:
    """Combine lists of synonyms into a stored value, dropping duplicates and
    keeping first-seen order. Returns '-' if there are none."""
    terms = [t for terms in term_lists for term in terms for t in split_synonyms(term)]
    return SEPARATOR.join(dict.fromkeys(terms)) or MISSING


def lock_current_synonyms(cur, variant_table: str, digests: Iterable[str]) -> Dict[str, str]:
    """Return {VRS_Digest: Synonyms} as currently stored, locking the rows.

    Two pipeline tasks extend this column and either may run first, or both at
    once. Reading it again just before updating, in the same transaction, keeps
    one from overwriting what the other added.
    """
    cur.execute(
        f'''SELECT "VRS_Digest", "Synonyms" FROM {variant_table}
            WHERE "VRS_Digest" = ANY(%s)
            ORDER BY "VRS_Digest" FOR UPDATE''',
        [list(digests)])
    return {digest: synonyms for digest, synonyms in cur.fetchall()}
