project = "Hooiwagen"
author = "Alexander Kolpakov"
language = "en"

extensions = ["sphinx.ext.extlinks", "sphinx.ext.mathjax"]
extlinks = {
    "manuscript": (
        "https://github.com/sashakolpakov/hooiwagen/blob/main/manuscripts/%s",
        "%s",
    ),
}

html_theme = "alabaster"
