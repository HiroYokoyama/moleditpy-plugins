/* Plugin authors shared by the Explorer and its rendering tests.
 *
 * PLUGIN_AUTHOR may list several people separated by commas. The first is the
 * repository owner (registration checks this); the rest are co-authors.
 */
const GITHUB_LOGIN = /^[A-Za-z0-9](?:[A-Za-z0-9]|-(?=[A-Za-z0-9])){0,38}$/;

function splitAuthors(value) {
    if (typeof value !== 'string') return [];
    return value.split(',').map(s => s.trim()).filter(Boolean);
}

function escapeAuthorText(text) {
    return text.replace(/[&<>"']/g, c => ({
        '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'
    }[c]));
}

function safeHttpUrl(url) {
    return typeof url === 'string' && /^https?:\/\//i.test(url) ? url : '';
}

/* One link per author: the first to the registry's authorUrl, a co-author to
 * their GitHub profile when the name is a valid GitHub login, else plain text. */
function renderAuthors(author, authorUrl) {
    const names = splitAuthors(author);
    if (names.length === 0) return escapeAuthorText('Unknown');
    return names.map((name, i) => {
        const href = i === 0
            ? safeHttpUrl(authorUrl)
            : (GITHUB_LOGIN.test(name) ? `https://github.com/${name}` : '');
        const text = escapeAuthorText(name);
        return href
            ? `<a href="${escapeAuthorText(href)}" target="_blank" rel="noopener">${text}</a>`
            : text;
    }).join(', ');
}

/* 'author:' search: a quoted value must equal one author; an unquoted value
 * matches part of any author. Case-insensitive. */
function matchesAuthor(author, queryValue) {
    const value = queryValue.trim().toLowerCase();
    const names = splitAuthors(author).map(n => n.toLowerCase());
    if (value.startsWith('"') && value.endsWith('"') && value.length >= 2) {
        return names.includes(value.slice(1, -1));
    }
    return names.some(n => n.includes(value));
}

if (typeof module !== 'undefined' && module.exports) {
    module.exports = { splitAuthors, renderAuthors, matchesAuthor };
}
