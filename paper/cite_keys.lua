-- cite_keys.lua (Version 5): used by build.py for the LaTeX output only, after --citeproc.
-- citeproc typesets every citation as plain numbers ("[2-4]"), which leaves the LaTeX source without the keys of the
-- references a number stands for; in a collapsed range the middle references do not appear at all. This filter appends
-- \cite{key1,key2,...} with all the keys of the citation, and build.py defines \cite to typeset nothing, so the PDF is
-- unchanged. certXiv's reference check reads these commands: without them it reports most references as uncited.
function Cite(el)
  local keys = {}
  for _, c in ipairs(el.citations) do
    keys[#keys + 1] = c.id
  end
  el.content:insert(pandoc.RawInline("latex", "\\cite{" .. table.concat(keys, ",") .. "}"))
  return el
end
