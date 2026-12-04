-- Keep boxed headings in the document hierarchy for Pandoc and the floating TOC.
function Div(div)
  if FORMAT:match("^html") and #div.classes == 1 and div.classes[1] == "custom-box"
      and #div.content == 1 and div.content[1].tag == "Header" then
    local heading = div.content[1]
    heading.classes:insert("custom-box")
    return heading
  end
end
