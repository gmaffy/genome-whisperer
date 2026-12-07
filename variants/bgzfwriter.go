package variants

import (
	"io"

	"github.com/gmaffy/genome-whisperer/utils"
)

type vpos = utils.VPos
type bgzfWriter = utils.BGZFWriter

func newBGZFWriter(w io.Writer, level int) *bgzfWriter {
	return utils.NewBGZFWriter(w, level)
}

func newBGZFWriterPool(w io.Writer, level, workers int) *bgzfWriter {
	return utils.NewBGZFWriterPool(w, level, workers)
}
