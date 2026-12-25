"""Exercise the Explorer's author rendering and 'author:' search with co-authors."""

from pathlib import Path
import shutil
import subprocess

import pytest


def test_explorer_authors():
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node is needed to run the Explorer JavaScript renderer")
    root = Path(__file__).resolve().parents[1]
    code = r"""
const assert = require('node:assert/strict');
const {splitAuthors, renderAuthors, matchesAuthor} = require('./explorer/authors.js');

assert.deepEqual(splitAuthors(' OwnerName , CoAuthorExample ,, '), ['OwnerName', 'CoAuthorExample']);
assert.deepEqual(splitAuthors(undefined), []);

// A single author keeps the registry link, as before.
const one = renderAuthors('OwnerName', 'https://github.com/OwnerName');
assert.equal(one, '<a href="https://github.com/OwnerName" target="_blank" rel="noopener">OwnerName</a>');

// Each co-author gets their own GitHub link.
const two = renderAuthors('OwnerName, CoAuthorExample', 'https://github.com/OwnerName');
assert.match(two, /href="https:\/\/github.com\/OwnerName"[^>]*>OwnerName<\/a>, /);
assert.match(two, /href="https:\/\/github.com\/CoAuthorExample"[^>]*>CoAuthorExample<\/a>/);

// A name that is not a GitHub login is shown as text, escaped.
const text = renderAuthors('OwnerName, Some Lab <x>', 'https://github.com/OwnerName');
assert.ok(text.endsWith(', Some Lab &lt;x&gt;'));
assert.ok(!text.includes('<x>'));

// Only http(s) URLs become links.
assert.equal(renderAuthors('OwnerName', 'javascript:alert(1)'), 'OwnerName');
assert.equal(renderAuthors('', ''), 'Unknown');

// 'author:' search finds a plugin by any of its authors.
assert.ok(matchesAuthor('OwnerName, CoAuthorExample', 'coauthor'));
assert.ok(matchesAuthor('OwnerName, CoAuthorExample', '"coauthorexample"'));
assert.ok(!matchesAuthor('OwnerName, CoAuthorExample', '"coauthor"'));
assert.ok(!matchesAuthor('OwnerName', 'coauthor'));
"""
    subprocess.run([node, "-e", code], cwd=root, capture_output=True, text=True, check=True)
