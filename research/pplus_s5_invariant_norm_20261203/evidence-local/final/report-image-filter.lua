function Image(image)
  if image.src == "invariant-flow.svg" then
    image.src = "evidence-local/final/invariant-flow.png"
  elseif image.src == "evidence-local/final/invariant-growth.svg" then
    image.src = "evidence-local/final/invariant-growth.png"
  end
  return image
end
