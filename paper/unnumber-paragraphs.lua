-- LaTeX \paragraph{} becomes a level-4 heading, which --number-sections then renders
-- as "4.3.0.1". Those are run-in lead-ins, not numbered subsections, so strip the
-- numbering from anything deeper than a subsection.
function Header(el)
  if el.level >= 4 then
    el.classes:insert("unnumbered")
  end
  return el
end
