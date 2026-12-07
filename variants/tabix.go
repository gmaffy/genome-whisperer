package variants

import "github.com/gmaffy/genome-whisperer/utils"

const tbiMaxPos = utils.TBIMaxPos

type indexEntry = utils.TabixIndexEntry

func writeTabix(path string, bw *bgzfWriter, entries []indexEntry) error {
	return utils.WriteTabix(path, bw, entries)
}
