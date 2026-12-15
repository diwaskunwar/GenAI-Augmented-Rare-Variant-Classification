-- The annexure is a separate document that refers back into the manuscript with the
-- xr package: \externaldocument{.aux/main} lets \ref{sec:results} resolve to "3" in the
-- PDF. Pandoc has no xr support, so in the DOCX every such reference came out as the
-- literal key -- "Section [sec:results]" -- wrapped in a hyperlink to a bookmark that
-- does not exist in that file. This filter reads the same .aux file tectonic wrote and
-- substitutes the number, leaving it as plain text: the target lives in another
-- document, so there is nothing in this one to link to.
--
-- Labels defined inside the annexure itself are left alone; pandoc numbers and links
-- those correctly on its own.

local numbers = {}

local function load_aux(path)
  local fh = io.open(path, "r")
  if not fh then return false end
  for line in fh:lines() do
    -- \newlabel{key}{{number}{page}...}  -- the number is the first inner group.
    local key, num = line:match("\\newlabel{([^}]*)}{{([^}]*)}")
    if key and num and not key:match("@") then
      -- A \label inside a theorem or subfigure can carry markup; keep digits and dots.
      num = num:gsub("\\[%a]+%s*", ""):gsub("[{}]", "")
      if num ~= "" then numbers[key] = num end
    end
  end
  fh:close()
  return true
end

function Pandoc(doc)
  if not load_aux(".aux/main.aux") then
    io.stderr:write("resolve-xr.lua: .aux/main.aux not found; cross-document "
                 .. "references will stay unresolved\n")
  end

  -- Collect the identifiers this document defines, so a local reference is untouched.
  local local_ids = {}
  doc:walk{ Block = function(b) if b.identifier and b.identifier ~= "" then
              local_ids[b.identifier] = true end end,
            Inline = function(i) if i.identifier and i.identifier ~= "" then
              local_ids[i.identifier] = true end end }

  local unresolved = 0
  return doc:walk{
    Link = function(el)
      local id = el.target:match("^#(.*)$")
      if not id or local_ids[id] then return nil end
      local num = numbers[id]
      if num then
        return pandoc.Str(num)          -- plain text: the target is another file
      end
      unresolved = unresolved + 1
      io.stderr:write("resolve-xr.lua: no number for '" .. id .. "'\n")
      return nil
    end
  }
end
