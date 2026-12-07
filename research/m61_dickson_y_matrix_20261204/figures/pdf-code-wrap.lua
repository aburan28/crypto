-- PDF-only presentation filter: permit line breaks in 64-digit SHA-256 spans.
-- The Markdown source and visible hash digits remain unchanged.
function Code(el)
  if #el.text == 64 and el.text:match("^[0-9a-f]+$") then
    local parts = {}
    for i = 1, 64, 16 do
      parts[#parts + 1] = el.text:sub(i, i + 15)
    end
    return pandoc.RawInline("latex", "\\texttt{" .. table.concat(parts, "\\allowbreak{}") .. "}")
  end
end
