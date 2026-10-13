-- LaTeX \includegraphics{fig1_pipeline} carries no extension so pandoc can resolve it
-- to the PDF copy, which Word cannot embed -- the image is then silently dropped and
-- the DOCX ships with no figures at all. Force the PNG for the Word build.
function Image(el)
  if not el.src:match("%.%a+$") then
    el.src = el.src .. ".png"
  end
  return el
end
